"""Independent replay of the water prefix tree and its local-axis equivalences."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations_with_replacement
import argparse, gzip, hashlib, json, os, pathlib, platform, shutil, struct, subprocess, sys, tempfile, time
import numpy as np

HERE=pathlib.Path(__file__).resolve().parent
DATA=HERE.parent
TOP=DATA.parent.parent
TYPES=((0,1,4),(5,6),(7,8,11),(12,13))
SHA={"transcript.bin.gz":"55dc9ad24b5bcae0a8f197605d8480c9e77595e832c9551f9f1cb525e329b9d3",
     "transport.bin.gz":"a6ae6ba16ef8fa6264feaa0b7c73aaceb925bd7a61fea60c733baf500c7d5451",
     "terminal.json.gz":"233a24e39ee636900dbb09b960ff8343114256ed28ef26745fe173486d7ce05a"}

def require(value,why):
    if not value:raise ValueError(why)
def load(name):
    raw=gzip.decompress((DATA/name).read_bytes())
    require(hashlib.sha256(raw).hexdigest()==SHA[name],f"checksum mismatch: {name}")
    return raw
def build(tmp):
    exe=tmp/("decode.exe" if os.name=="nt" else "decode")
    comp=next((shutil.which(x) for x in ("c++","clang++","g++") if shutil.which(x)),None)
    if comp:
        subprocess.run([comp,"-std=c++17","-O3","-march=native",str(HERE/"decode.cpp"),"-o",str(exe)],cwd=tmp,check=True)
    elif os.name=="nt":
        import ctypes
        avx=platform.machine().lower() in ("amd64","x86_64") and ctypes.windll.kernel32.IsProcessorFeaturePresent(40)
        arch="/arch:AVX2" if avx else ""
        if shutil.which("cl"):
            flags=[arch] if arch else []
            subprocess.run(["cl","/nologo","/std:c++17","/EHsc","/O2",*flags,str(HERE/"decode.cpp"),f"/Fe:{exe}"],cwd=tmp,check=True)
        else:
            tool=pathlib.Path(os.environ["ProgramFiles(x86)"])/"Microsoft Visual Studio/Installer/vswhere.exe"
            base=subprocess.check_output([str(tool),"-latest","-products","*","-requires","Microsoft.VisualStudio.Component.VC.Tools.x86.x64","-property","installationPath"],text=True).strip()
            vc=pathlib.Path(base)/"VC/Auxiliary/Build/vcvars64.bat"
            if not vc.is_file():raise RuntimeError("A C++17 compiler is required")
            subprocess.run([str(HERE/"build_msvc.cmd"),str(vc),str(HERE/"decode.cpp"),str(exe),arch],cwd=tmp,check=True)
    else:raise RuntimeError("Put clang++ or g++ on PATH, or use --decoder")
    return exe

def unpack(tmp):
    raw=load("transcript.bin.gz");require(raw[:8]==b"WAT1"+struct.pack("<I",211),"invalid transcript header")
    cursor=8
    for i in range(211):
        size,=struct.unpack_from("<I",raw,cursor);cursor+=4
        require(0<size<=len(raw)-cursor,"invalid part length")
        (tmp/f"part-{i}.bin").write_bytes(raw[cursor:cursor+size]);cursor+=size
    require(cursor==len(raw),"trailing data in transcript")

def subgroup(words):
    sys.path.insert(0,str(TOP/"orbital-order/global/independent"))
    from occupation import conjugate
    gens=[]
    for block in TYPES:
        for a,b in zip(block,block[1:]):
            p=list(range(14));p[a],p[b]=p[b],p[a];gens.append(tuple(p))
    gens.append(tuple((i+7)%14 for i in range(14)))
    for p in gens:
        require({conjugate(w,p)[1] for w in words}==set(words),"source stabilizer failed")
    group=[tuple(range(14))];seen=set(group)
    for member in group:
        for g in gens:
            p=tuple(g[i] for i in member)
            if p not in seen:group.append(p);seen.add(p)
    require(len(group)==288,"unexpected subgroup size")
    return np.array(group,dtype=np.uint8)

def precedences(perms):
    before=np.zeros_like(perms,dtype=np.uint16);row=np.arange(len(perms));mask=np.zeros(len(perms),dtype=np.uint16)
    for col in perms.T:
        before[row,col]=mask;mask|=np.uint16(1)<<col.astype(np.uint16)
    return before

def transport(words,opens):
    group=subgroup(words);total=len(opens)
    order=np.array(sorted(opens),dtype=np.uint8)
    links=np.frombuffer(load("transport.bin.gz"),dtype=[("switch","u1"),("rep","<u2")])
    require(total==9767 and len(links)==total and max(links["switch"])<64,"bridge count or code invalid")
    terminal=[tuple(row[0]) for row in json.loads(load("terminal.json.gz"))]
    require(len(terminal)==len(set(terminal))==267,"terminal row directory invalid")
    # Recover the entire null space from the real source words. For a given wire j
    # the transported Z bit can differ only by zero or by that same wire's X bit.
    endpoints={sum(1<<i for i,c in enumerate(w) if c in "XY") for w in words}
    all_masks=np.arange(1<<14,dtype=np.uint16);population=np.array([i.bit_count() for i in range(1<<14)],dtype=np.uint8)
    possible=all_masks
    for x in endpoints:possible=possible[(population[possible&x]&1)==0]
    kernel=np.zeros(1<<14,dtype=bool);kernel[possible]=True
    accept=np.stack([kernel|kernel[all_masks^(1<<i)] for i in range(14)])
    # Decode the supplied 6-bit row convention by explicit 14x3 and symmetric
    # 3x3 products over GF(2). Accept the resulting wire maps only after the
    # independently recovered source kernel confirms their local action.
    basis=np.array((127,16256,1032),dtype=np.uint16)
    V=((basis[None,:]>>np.arange(14)[:,None])&1).astype(np.uint8);matrices=[]
    for code in range(64):
        M=np.zeros((3,3),dtype=np.uint8)
        for bit,(i,j) in enumerate(combinations_with_replacement(range(3),2)):
            M[i,j]=M[j,i]=(code>>bit)&1
        edges=(V@M@V.T)&1;np.fill_diagonal(edges,0)
        matrices.append(np.sum(edges*(np.uint16(1)<<np.arange(14)),axis=1,dtype=np.uint16))
    before=precedences(order);after=before^np.array(matrices)[links["switch"]]
    target=np.argsort(population[after],axis=1).astype(np.uint8)
    require(np.array_equal(precedences(target),after),"transport fails to give a total order")
    require(np.all(accept[np.arange(14),before^after]),"transport fails the Pauli-axis test")
    # Minimize over the explicitly generated subgroup instead of relying on the
    # generator's canonicalization procedure.
    reached=set();outside=0
    for q,link in zip(target,links):
        canonical=tuple(min(bytes(row) for row in group[:,q]))
        rep=int(link["rep"])
        if rep==65535:
            require(canonical not in opens,"rescued row has an open target");outside+=1
        else:
            require(rep<len(terminal) and terminal[rep]==canonical,"incorrect terminal class")
            reached.add(rep)
    require(outside==7751 and len(reached)==267,"transport coverage mismatch")
    return dict(source_kernel=list(map(int,possible)),open_classes=total,transported_to_primary=outside,
                terminal_classes=len(reached),terminal_labeled_orders=288*(total-outside))

def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("--decoder",type=pathlib.Path,help="optional precompiled decode.cpp")
    args.add_argument("--smoke",action="store_true",help="check root 0 only")
    opts=args.parse_args();start=time.perf_counter()
    source=TOP/"inputs/H2OJW.txt";words=source.read_text(encoding="ascii").splitlines()
    require(hashlib.sha256(("\n".join(words)+"\n").encode()).hexdigest()=="5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5","ordered source differs")
    with tempfile.TemporaryDirectory() as name:
        tmp=pathlib.Path(name);unpack(tmp);exe=opts.decoder.resolve() if opts.decoder else build(tmp)
        roots=[0] if opts.smoke else range(211)
        def part(i):
            res=subprocess.run([str(exe),str(source),str(tmp),str(i)],capture_output=True,check=True,text=True)
            lines=res.stdout.splitlines(); require(lines and lines[-1].startswith("R "),"missing root summary")
            idx,*counts=map(int,lines[-1].split()[1:]);require(idx==i and len(counts)==5,"wrong root summary")
            opens=[]
            for l in lines[:-1]:
                require(l.startswith("S "),"unexpected record text")
                p=tuple(map(int,l.split()[1:]));require(sorted(p)==list(range(14)),"malformed open order");opens.append(p)
            require(len(opens)==counts[2],"mismatched open count");return counts,opens
        with ThreadPoolExecutor(max_workers=2) as pool:records=list(pool.map(part,roots))
        sums=[sum(row[0][i] for row in records) for i in range(5)]
        opened={p for row in records for p in row[1]};require(len(opened)==sums[2],"duplicate open ordering")
        report=dict(roots=len(records),nodes=sums[0],prefix_cliques=sums[1],accepted_pair_checks=sums[1]*51681,
                    primary_open=sums[2],primary_labeled_certified=sums[3],primary_labeled_open=sums[4])
        if not opts.smoke:
            require(sums==[3563452,2647765,9767,87175478304,2812896],"primary census mismatch")
            report["transports"]=transport(words,opened)
        # The prefix verifier must reject a leaf-escape marker at a depth-three root.
        (tmp/"part-0.bin").write_bytes(bytes([255]))
        bad=subprocess.run([str(exe),str(source),str(tmp),"0"],capture_output=True)
        require(bad.returncode!=0,"malformed transcript accepted")
    report["seconds"]=round(time.perf_counter()-start,3);print(json.dumps(report,indent=2))
if __name__=="__main__":main()
