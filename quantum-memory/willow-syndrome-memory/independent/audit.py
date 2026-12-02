"""Independent detector and physical-channel support replay for the Willow colour code."""
import argparse
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path
import numpy as np
import stim

HERE = Path(__file__).resolve().parent
TIMES = {14, 22, 30, 38, 46}


def window(circuit, lag=6):
    coords = circuit.get_detector_coordinates()
    rounds = max(int(v[2]) for v in coords.values())
    t = (rounds - 1 - lag) // 2
    layers = []
    for layer in [t, t + 1, t + lag, t + 1 + lag]:
        assert 0 < layer < rounds
        layer_coords = {(x, y, k): i for i, (x, y, z, k) in coords.items() if z == layer}
        assert len(layer_coords) == 18
        layers.append(layer_coords)
    ids = sorted(layers[0])
    assert all(set(x) == set(ids) for x in layers)
    indices = [[m[k] for k in ids] for m in layers]
    # Each group consists of the same fourth Stim coordinate (red/green/blue, X/Z).
    groups = [[j for j, k in enumerate(ids) if k[2] == check_type]
              for check_type in sorted({k[2] for k in ids})]
    assert len(groups) == 6 and all(len(g) == 3 for g in groups)
    return indices, groups


def dem_supports(dem):
    events = set()
    for instr in dem.flattened():
        if instr.type == 'error':
            value = 0
            for target in instr.targets_copy():
                if target.is_relative_detector_id():
                    value ^= 1 << target.val
            if value:
                events.add(value)
    return events


def physical_supports(circuit, early, late):
    """Propagate Pauli frame flips backwards. Also track the full support of each categorical error location."""
    instructions = list(circuit.flattened())
    records = [0] * circuit.num_measurements
    i = j = 0
    for instr in instructions:
        if instr.name == 'M':
            i += len(instr.targets_copy())
        if instr.name == 'DETECTOR':
            for target in instr.targets_copy():
                assert target.is_measurement_record_target
                records[i + target.value] ^= 1 << j
            j += 1
    assert i == circuit.num_measurements and j == circuit.num_detectors
    x = [0] * circuit.num_qubits
    z = x.copy()
    events = set()
    counts = Counter()
    tick = circuit.num_ticks
    early_ticks, late_ticks = set(), set()
    def channel(effects):
        support = 0
        for value in effects:
            support |= value
            if value:
                events.add(value)
        if support & early:
            early_ticks.add(tick)
        if support & late:
            late_ticks.add(tick)
        counts['locations'] += 1
        counts['touch_early'] += bool(support & early)
        counts['touch_late'] += bool(support & late)
        counts['touch_both'] += bool(support & early) and bool(support & late)
    for ins in reversed(instructions):
        n = ins.name
        if n == 'TICK':
            tick -= 1
            continue
        if n in {'QUBIT_COORDS', 'DETECTOR', 'OBSERVABLE_INCLUDE', 'SHIFT_COORDS','TICK','X','Y','Z'}:
            continue
        q = [target.value for target in ins.targets_copy()]
        if n == 'DEPOLARIZE2':
            for a, b in zip(q[::2], q[1::2]):
                ax, az, bx, bz = x[a], z[a], x[b], z[b]
                channel([u ^ v for u in (0, ax, az, ax^az) for v in (0, bx, bz, bx^bz)])
        elif n == 'DEPOLARIZE1':
            for a in q:
                channel((x[a],z[a],x[a]^z[a]))
        elif n == 'X_ERROR':
            for a in q:
                channel((x[a],))
        elif n == 'CZ':
            for a,b in zip(q[::2], q[1::2]):
                x[a] ^= z[b]
                x[b] ^= z[a]
        elif n == 'H':
            for a in q:
                x[a],z[a] = z[a],x[a]
        elif n == 'M':
            for a in q[::-1]:
                i -= 1
                if ins.gate_args_copy():
                    channel((records[i],))
                x[a] ^= records[i]
                z[a] = 0
        elif n == 'R':
            for a in q:
                x[a] = z[a] = 0
        else:
            raise ValueError(n)
    assert i == 0 and tick == 0
    counts['latest_early_tick'] = max(early_ticks)
    counts['earliest_late_tick'] = min(late_ticks)
    counts['separation_ticks'] = min(late_ticks) - max(early_ticks)
    assert counts['separation_ticks'] > 0
    assert events == dem_supports(circuit.detector_error_model(decompose_errors=False, flatten_loops=True))
    return dict(counts)


def signed_statistics(bits, indices, groups):
    early = np.stack((bits[:, indices[0]],bits[:,indices[1]]),axis=1).astype(np.int16)
    late = np.stack((bits[:, indices[2]],bits[:,indices[3]]),axis=1).astype(np.int16)
    a = early[1::2] - early[::2]
    b = late[1::2] - late[::2]
    dot = (a*b).sum(axis=(1,2))
    cross = np.zeros(len(dot),np.int64)
    for group in groups:
        # Remove self matches, leaving the 6 ordered pairs per 3-check group.
        u,v = a[:,:,group],b[:,:,group]
        cross += ((u.sum(axis=2)*v.sum(axis=2))-(u*v).sum(axis=2)).sum(axis=1)
    return {
        'same_cov':float(dot.mean()/72),
        'mean_other_cov_same_type':float(cross.mean()/144),
        'excess_same_cov':float((2*dot-cross).mean()/144),
        'pair_score_histogram':[int(v) for v in np.bincount(dot+36,minlength=73)],
        'same_pair_score':int(dot.sum()), 'same_pair_square_sum':int(dot@dot),
        'specific_score':int((2*dot-cross).sum()),
        'specific_square_sum':int((2*dot-cross)@(2*dot-cross)),
        'within100':float(((early*late).reshape(-1,100,36).mean(axis=1) -
                  early.reshape(-1,100,36).mean(axis=1)*late.reshape(-1,100,36).mean(axis=1)).mean()*100/99),
        'same_blocks':[float(g.mean()/72) for g in dot.reshape(-1,500)],
    }


def audit(public, extra):
    paths=sorted(p for p in (extra/'color_code_distance_5').glob('*/*/r*/circuit_noisy_si1000.stim')
                 if p.parent.name != 'r006')
    table={}
    for path in paths:
        rel=path.parent.relative_to(extra)
        src=public/rel
        noisy=stim.Circuit.from_file(path)
        circuit=stim.Circuit.from_file(src/'circuit_ideal.stim')
        # The default rejects nondeterministic detectors; no gauge projection is permitted.
        ideal_dem=circuit.detector_error_model(allow_gauge_detectors=False)
        assert not dem_supports(ideal_dem)
        indices,groups=window(circuit)
        early=sum(1<<i for layer in indices[:2] for i in layer)
        late=sum(1<<i for layer in indices[2:] for i in layer)
        assert noisy.get_detector_coordinates()==circuit.get_detector_coordinates()
        counts=physical_supports(noisy,early,late)
        assert counts.get('touch_both',0)==0
        dem_counts={}
        for name in ['tesseract_decoder_with_frequency_calibrated_prior','tesseract_decoder_with_si1000_prior']:
            dem=stim.DetectorErrorModel.from_file(src/'decoding_results'/name/'error_model.dem')
            supports=dem_supports(dem)
            assert not any((s&early) and (s&late) for s in supports)
            dem_counts[name]=len(supports)
        label='/'.join(rel.parts[-3:])
        info={'location_counts':counts,'dem_support_counts':dem_counts}
        rounds=int(path.parent.name[1:])
        if rounds in TIMES:
            shots=stim.read_shot_data_file(path=path.parent/'measurements.b8',format='b8',num_measurements=circuit.num_measurements)
            assert circuit.num_sweep_bits==0 and (path.parent/'sweep_bits.b8').stat().st_size==0
            events=circuit.compile_m2d_converter().convert(measurements=shots, append_observables=False)
            data=(src/'detection_events.b8').read_bytes()
            packed=np.packbits(events,axis=1,bitorder='little').tobytes()
            assert events.shape==(10000,18*rounds) and data==packed
            info.update(signed_statistics(events,indices,groups))
            info['packed_detectors_sha256']=sha256(packed).hexdigest()
        table[label]=info
    return table


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--public',type=Path,help='Extracted release root, including color_code_distance_5/')
    parser.add_argument('--extra',type=Path,help='Optional second root containing noisy circuits and physical measurements')
    parser.add_argument('--archive',type=Path,help='Original zipped Zenodo release; extracts only used members to a temporary folder')
    parser.add_argument('--output',type=Path,default=HERE/'result.json')
    a=parser.parse_args()
    if a.archive:
        import tempfile
        import zipfile
        from contextlib import ExitStack
        with ExitStack() as stack:
            tmp=Path(stack.enter_context(tempfile.TemporaryDirectory()))
            reader=stack.enter_context(zipfile.ZipFile(a.archive))
            for name in reader.namelist():
                parts=Path(name).parts
                if (len(parts)<5 or parts[0]!='color_code_distance_5'
                        or parts[1] not in {'traditional_calibration','traditional_calibration_and_rl_fine_tuning'}
                        or parts[2] not in {'X','Z'} or parts[3] not in {f'r{n:03d}' for n in range(10,51,4)}):
                    continue
                suffix='/'.join(parts[4:])
                basic=suffix in {'circuit_ideal.stim','circuit_noisy_si1000.stim'} or (
                    suffix in {'decoding_results/tesseract_decoder_with_frequency_calibrated_prior/error_model.dem',
                               'decoding_results/tesseract_decoder_with_si1000_prior/error_model.dem'})
                raw=(int(parts[3][1:]) in TIMES and suffix in {'measurements.b8','sweep_bits.b8','detection_events.b8'})
                if basic or raw:
                    target=tmp.joinpath(*parts)
                    target.parent.mkdir(parents=True,exist_ok=True)
                    target.write_bytes(reader.read(name))
            table=audit(tmp,tmp)
    elif a.public:
        table=audit(a.public,a.extra or a.public)
    else:
        parser.error('pass --archive or --public')
    assert len(table)==44
    a.output.write_text(json.dumps(table,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    for c in ['traditional_calibration','traditional_calibration_and_rl_fine_tuning']:
        for b in ['X','Z']:
            rows=[r for k,r in table.items() if k.startswith(c+'/'+b+'/') and 'same_cov' in r]
            assert len(rows)==5
            print(c,b,'same/other/excess/within100',*[round(np.mean([r[m] for r in rows]),7) for m in ['same_cov','mean_other_cov_same_type','excess_same_cov','within100']],flush=True)
