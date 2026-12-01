"""Audit one fixed local readout for every spin occupation of six spatial orbitals."""
import argparse,contextlib,gzip,hashlib,importlib.util,io,json,math,tempfile,time,zipfile
from fractions import Fraction
from pathlib import Path

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("six_orbital_integral_check",HERE.parent/"verify.py")
checker=importlib.util.module_from_spec(spec);spec.loader.exec_module(checker)

def demand(value,why):
    if not value:raise ValueError(why)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sector",nargs=2,type=int,metavar=("UP","DOWN"),help="default checks all 49 sectors")
    parser.add_argument("--shot",nargs=3,metavar=("INTEGRAL","SETTING","OUTCOME"),help="example: --sector 3 3 --shot v,0,3,2,4 0 0x1")
    parser.add_argument("--energy-shot",nargs=3,metavar=("COEFFICIENTS_JSON","SETTING","OUTCOME"),help="integral coefficients keyed by h,p,q or v,p,q,r,s")
    args=parser.parse_args()
    if (args.shot or args.energy_shot) and not args.sector:parser.error("scoring a shot requires --sector UP DOWN")
    start=time.perf_counter()
    bases=json.loads((HERE/"settings.json").read_bytes())
    demand(len(bases)==len(set(bases)) and all(len(b)==12 and set(b)<=set("XYZ") for b in bases),"malformed shared basis list")
    sectors=[(n,m) for n in range(7) for m in range(7)]
    requested=[tuple(args.sector)] if args.sector else sectors
    demand(all(s in sectors for s in requested),"spin occupations must lie between zero and six")
    n_matrices=n_entries=0
    with zipfile.ZipFile(HERE/"recipes.zip") as archive, tempfile.TemporaryDirectory() as name:
        names={f"recipes-{n}-{m}.json.gz" for n,m in sectors}|{"manifest.json"}
        demand(set(archive.namelist())==names and len(archive.namelist())==len(names),"wrong archive contents")
        manifest=json.loads(archive.read("manifest.json"))
        index={tuple(row["occupations"]):row for row in manifest}
        demand(set(index)==set(sectors) and len(manifest)==49,"sector manifest mismatch")
        for n,m in requested:
            raw=archive.read(f"recipes-{n}-{m}.json.gz");row=index[n,m]
            demand(hashlib.sha256(raw).hexdigest()==row["sha256"],"recipe checksum mismatch")
            data=json.loads(gzip.decompress(raw))
            demand(data["sector"]==[n,m] and data["settings"]==bases,"sector or fixed-settings mismatch")
            file=Path(name)/"packet.json.gz";file.write_bytes(raw)
            with contextlib.redirect_stdout(io.StringIO()):checker.run(file)
            d=math.comb(6,n)*math.comb(6,m)
            demand(len(checker.states)==d==row["dimension"] and len(data["recipes"])==row["n_integrals"]==252,"dimension mismatch")
            n_matrices+=252;n_entries+=252*d*d
            available={",".join(map(str,r["integral"])):r for r in data["recipes"]}
            if args.shot:
                key,k,y=args.shot;print(checker.score(available[key],bases,int(k),int(y,0)))
            if args.energy_shot:
                path,k,y=args.energy_shot;values=json.loads(Path(path).read_text(),parse_float=Fraction)
                demand(isinstance(values,dict) and set(values)<=set(available),"unknown coefficient")
                print(sum(Fraction(c)*checker.score(available[g],bases,int(k),int(y,0)) for g,c in values.items()))
    print(f"Exactly verified {n_matrices:,} integral-generator matrices ({n_entries:,} complex entries) "
          f"across {len(requested)} sectors using the same {len(bases)} bases in {time.perf_counter()-start:.2f} s.")
if __name__=="__main__":main()
