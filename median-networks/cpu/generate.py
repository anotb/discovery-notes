"""Generate independent-window and image-filter kernels from hash-checked bundled circuits."""
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
import argparse
import hashlib
import json

HERE=Path(__file__).resolve().parent

def emit(data, kind):
    n, size, depth = (data[k] for k in ("N", "L", "D"))
    pair = data.get("outputs", [n // 2 - 1, n // 2])
    comparator_list = data["nw"]
    assert len(comparator_list) == size
    vars = list(range(n))
    ops = []
    for a, b in comparator_list:
        x, y = vars[a], vars[b]
        vars[a] = n+len(ops)
        ops.append(("lo", x, y))
        vars[b] = n+len(ops)
        ops.append(("hi", x, y))
    a, b = [vars[i] for i in pair]
    # Every function returns the two middle values in ascending order.
    outputs = [n+len(ops), n+len(ops)+1]
    ops.extend([("lo", a, b), ("hi", a, b)])
    need = set(outputs)
    for i in reversed(range(len(ops))):
        if n+i in need:
            need.update(ops[i][1:])
    funcs = []
    for scalar in (False,True):
        mode = "scalar" if scalar else "avx2"
        vtype = "int32_t" if scalar else "__m256i"
        lanes = 1 if scalar else 8
        name = f"{mode}_{n}_{kind}"
        funcs.append(f"NOINLINE void {name}(const int32_t* RESTRICT p, int32_t* RESTRICT o, int windows) {{")
        funcs.append("  #pragma loop(no_vector)")
        funcs.append(f"  for (int j=0; j<windows; j+={lanes}, p+={lanes*n}, o+={2*lanes}) {{")
        for i in range(n):
            if i not in need:continue
            expr=f"p[{i}]" if scalar else f"_mm256_loadu_si256((const __m256i*)(p+{i*8}))"
            funcs.append(f"    {vtype} v{i} = {expr};")
        for i,(op,x,y) in enumerate(ops):
            if n+i not in need:continue
            stem = "min" if op=="lo" else "max"
            fun = "std::"+stem if scalar else "_mm256_"+stem+"_epi32"
            funcs.append(f"    {vtype} v{n+i} = {fun}(v{x},v{y});")
        for j,out in enumerate(outputs):
            line=f"o[{j}] = v{out};" if scalar else f"_mm256_storeu_si256((__m256i*)(o+{j*8}),v{out});"
            funcs.append("    "+line)
        funcs.extend(["  }","}"])
    return funcs


def emit_image(d, name):
    wire=list(range(25));ops=[]
    for a,b in d['nw']:
        x,y=wire[a],wire[b];wire[a],wire[b]=25+len(ops),26+len(ops)
        ops.extend([('min',x,y),('max',x,y)])
    out=wire[12];needed={out}
    for i in reversed(range(len(ops))):
        if 25+i in needed:needed.update(ops[i][1:])
    lines=[]
    for mode,lanes in [('avx2',32),('scalar',1)]:
        T='__m256i' if lanes==32 else 'uint8_t'
        lines+=[f'NOINLINE void {mode}_{name}(const uint8_t* RESTRICT p, uint8_t* RESTRICT out) {{',
                '  for(int y=0;y<H;y++){', '    #pragma loop(no_vector)',
                f'    for(int x=0;x<W;x+={lanes}){{']
        for i in range(25):
            if i in needed:
                load=f'p+(y+{i//5})*(W+4)+x+{i%5}'
                e=f'_mm256_loadu_si256((const __m256i*)({load}))' if lanes==32 else f'*({load})'
                lines.append(f'      {T} v{i} = {e};')
        for i,(kind,a,b) in enumerate(ops):
            if 25+i in needed:
                op=f'_mm256_{kind}_epu8' if lanes==32 else f'std::{kind}'
                lines.append(f'      {T} v{25+i} = {op}(v{a},v{b});')
        lines+= [f'      _mm256_storeu_si256((__m256i*)(out+y*W+x),v{out});' if lanes==32 else f'      out[y*W+x]=v{out};',
                 '    }','  }','}']
    return lines


def build(target):
    target.mkdir(parents=True, exist_ok=True)
    manifest=json.loads((HERE/'sources.json').read_text())['networks']
    groups=defaultdict(list)
    with ZipFile(HERE/'circuits.zip') as z:
        assert sorted(z.namelist())==sorted(x['entry'] for x in manifest)
        for x in manifest:
            b=z.read(x['entry'])
            if hashlib.sha256(b).hexdigest()!=x['sha256']:
                raise ValueError('Circuit hash mismatch: '+x['entry'])
            data=json.loads(b)
            assert tuple(data[k] for k in ['N','L','D'])==tuple(x[k] for k in ['N','L','D'])
            name=('newnet' if x['entry'].startswith('new/') else f"a{x['L']}_{x['D']}")
            groups[x['N']].append((name,data))
    body=[];table=[];labels=[]
    for n,paths in sorted(groups.items()):
        if n==25:
            src=[]
            for name,data in paths:src.extend(emit_image(data,name))
            src+=['const ImageKernel img[][2]={'+','.join('{avx2_'+k+',scalar_'+k+'}' for k,_ in paths)+'};',
                  'const char* labels[]={'+','.join('"'+k+'"' for k,_ in paths)+'};']
            (target/'images.inc').write_text('\n'.join(src)+'\n')
            continue
        paths.sort(key=lambda p:(p[0]!='newnet',p[1]['L'],p[1]['D']))
        for name,data in paths:body.extend(emit(data,name))
        table.append("{"+", ".join(f"{{avx2_{n}_{k}, scalar_{n}_{k}}}" for k,_ in paths)+"}")
        labels.append("{"+",".join(f'"{k}"' for k,_ in paths)+"}")
    body.append("const std::vector<std::vector<std::array<Kernel,2>>> kernels = {\n"+",\n".join(table)+"};")
    body.append("const std::vector<std::vector<const char*>> labels = {\n"+",\n".join(labels)+"};")
    (target/'kernels.inc').write_text('\n'.join(body)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination',type=Path)
    build(parser.parse_args().destination)
