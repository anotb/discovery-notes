"""Verify the global admission-count upper bound, displacement bound, schedules and scores."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from zipfile import ZipFile

from delay import delayed

HERE = Path(__file__).resolve().parent
MODEL_HASH = "37061eb156c592feac39f5f148a5cfe4b594a57853638b0f2b041dd84c8f90e0"
REFERENCE_HASH = "bc5a459837bff2c0635ac6dd1b6c3faad2d3da00e5ead39836368e5efbb729cc"


def bound(case):
    patients=case["patients"]
    pools={s["id"]:s["max_surgery_time"] for s in case["surgeons"]}
    upper={}
    for sid,days in pools.items():
        group=[p for p in patients if p["surgeon_id"]==sid]
        must=[p for p in group if p["mandatory"]]
        elective=sorted(p["surgery_duration"] for p in group if not p["mandatory"])
        avail=sum(days)-sum(p["surgery_duration"] for p in must)
        upper[sid]=len(must)+sum(x<=avail for x in accumulate(elective))
    assert sum(upper.values())==590 and upper["s4"]==46
    cap=pools["s4"]
    group=[p for p in patients if p["surgeon_id"]=="s4"]
    people={p["id"]:p for p in group}
    early=sorted(p["surgery_duration"] for p in group if p["surgery_release_day"]<=1)
    assert cap[0:2]==[0,360] and early==[90,90,300,300,300,300]
    assert min(p["surgery_duration"] for p in group)==90
    for q,slots in [("p299",[9]),("p302",[22,25])]:
        p=people[q]
        assert p["mandatory"] and p["surgery_duration"]==300
        days=range(p["surgery_release_day"],p["surgery_due_day"]+1)
        assert [d for d in days if cap[d]>=300]==slots
        assert all(cap[d]==360 for d in slots)
    mandatory=[p for p in group if p["mandatory"]]
    elective=sorted(p["surgery_duration"] for p in group if not p["mandatory"])
    assert len(mandatory)==35 and sum(p["surgery_duration"] for p in mandatory)==6660
    assert sum(cap)==8400 and sum(elective[:11])==1620
    assert 6660+1620+3*60>8400
    upper["s4"]=45
    return upper


def compare(case, reference, schedule):
    p={q["id"]:q for q in case["patients"]}
    def planned(s):
        assignments={a["id"]:a for a in s["patients"]}
        assert len(s["patients"])==len(assignments)==len(p) and set(assignments)==set(p)
        return {k:v for k,v in assignments.items() if isinstance(v["admission_day"],int)}
    old,now=planned(reference),planned(schedule)
    assert set(old)<=set(now)
    assert {k for k,q in p.items() if q["mandatory"]}<=set(now)
    nskills={s["id"]:s["max_surgery_time"].copy() for s in case["surgeons"]}
    for k,a in old.items():
        q=p[k];nskills[q["surgeon_id"]][a["admission_day"]]-=q["surgery_duration"]
    for k in set(p)-set(old):
        q=p[k];assert max(nskills[q["surgeon_id"]][q["surgery_release_day"]:])<q["surgery_duration"]
    added=sorted(set(now)-set(old))
    changes={k:[old[k]["admission_day"],now[k]["admission_day"]] for k in sorted(old)
             if old[k]["admission_day"]!=now[k]["admission_day"]}
    def spills(s):return {k for k,v in s.items() if v["admission_day"]+p[k]["length_of_stay"]>case["days"]}
    shifts=[b-a for a,b in changes.values()]
    new=now.get("p297")
    if added:
        assert added==["p297"] and new["admission_day"]+p["p297"]["length_of_stay"]<=case["days"]
    return dict(admitted=len(now),optional=sum(not p[k]["mandatory"] for k in now),added=added,
                new_day=new["admission_day"] if new else None,changed_admissions=changes,
                delayed=sum(t>0 for t in shifts),advanced=sum(t<0 for t in shifts),
                longest_delay=max(shifts,default=0),maximum_absolute_shift=max(map(abs,shifts),default=0),
                existing_net_delay=sum(shifts),full_stays=len(now)-len(spills(now)),spill_stays=len(spills(now)),
                existing_new_spills=sorted((spills(now)-spills(old))&set(old)),
                existing_spills_resolved=sorted(spills(old)-spills(now)),
                existing_ward_changes=sum(old[k]["room"]!=now[k]["room"] for k in old),
                existing_theatre_changes=sum(old[k]["operating_theater"]!=now[k]["operating_theater"] for k in old),
                total_delay=sum(a["admission_day"]-p[k]["surgery_release_day"] for k,a in now.items()),
                occupied_theatre_days=len({(a["admission_day"],a["operating_theater"]) for a in now.values()}))


def read_inputs():
    with ZipFile(HERE/"inputs.zip") as z:
        inst=z.read("m28.json");ref=z.read("reference.json")
    assert sha256(inst).hexdigest()==MODEL_HASH and sha256(ref).hexdigest()==REFERENCE_HASH
    return inst,ref


def official(binary,instance,plan):
    output=subprocess.check_output([str(binary),str(instance),str(plan)],text=True)
    assert "Total violations = 0" in output
    costs={name:int(x) for name,x in re.findall(r"^([A-Za-z]+)\.+(\d+)\s+\(",output,re.M)}
    total=int(re.search(r"Total cost = (\d+)",output)[1])
    assert len(costs)==8 and sum(costs.values())==total
    return dict(total=total,hard_violations=0,components=costs)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--validator",type=Path,help="Run an existing official validator executable.")
    parser.add_argument("--official",action="store_true",help="Download pinned official source and build the validator.")
    parser.add_argument("--report",type=Path)
    args=parser.parse_args()
    if not __debug__:raise SystemExit("Run with assertions enabled.")
    inst,ref=read_inputs();case=json.loads(inst);reference=json.loads(ref);limits=bound(case)
    files={"reference":ref,"primary":(HERE/"sol_m28.json").read_bytes()}
    with ZipFile(HERE/"alternatives.zip") as z:
        for n in ("fixed_588_initial","fixed_588","minimum_delay_589"):files[n]=z.read(n+".json")
    assert sum(limits.values())==589
    # The 588-patient reference saturates all surgeon bounds except s3.
    patients={p["id"]:p for p in case["patients"]}
    active={a["id"] for a in reference["patients"] if isinstance(a["admission_day"],int)}
    counts=Counter(patients[k]["surgeon_id"] for k in active)
    assert {s:limits[s]-counts[s] for s in limits if limits[s]>counts[s]}=={"s3":1}
    surgeon_minutes=sum(next(s["max_surgery_time"] for s in case["surgeons"] if s["id"]=="s3"))
    spare=surgeon_minutes-sum(patients[k]["surgery_duration"] for k in active if patients[k]["surgeon_id"]=="s3")
    assert [k for k,p in patients.items() if k not in active and p["surgeon_id"]=="s3" and p["surgery_duration"]<=spare]==["p297"]
    negative=delayed(case,reference,"p297",(28,4),False)
    assert not negative["feasible"]
    details={}
    with tempfile.TemporaryDirectory() as temp:
        work=Path(temp);network=work/"m28.json";network.write_bytes(inst)
        binary=args.validator.resolve() if args.validator else None
        if args.official:
            sys.path.insert(0,str(HERE.parent))
            from replay import compile_validator
            binary=compile_validator(work)
        for name,data in files.items():
            details[name]=compare(case,reference,json.loads(data))
            if binary:
                path=work/(name+".json");path.write_bytes(data)
                details[name]["official"]=official(binary,network,path)
    assert details["primary"]["admitted"]==589 and details["minimum_delay_589"]["maximum_absolute_shift"]==5
    assert details["fixed_588"]["changed_admissions"]=={}
    if binary:
        assert {k:v["official"]["total"] for k,v in details.items()}=={
            "reference":42946,"primary":42758,"fixed_588_initial":42681,"fixed_588":42661,"minimum_delay_589":42837
        }
    report=dict(maximum=589,upper_by_surgeon=limits,minimum_delay_proof=negative,schedules=details)
    if args.report:args.report.write_text(json.dumps(report,indent=2)+"\n")
    print("Global admission maximum 589. Retaining the 588-patient reference requires at least one five-day postponement to reach it.")
    for key,r in details.items():
        print(key,r["admitted"],"admissions,",r["full_stays"],"complete stays,",len(r["changed_admissions"]),"old dates changed",r.get("official",{}).get("total",""))


if __name__=="__main__":main()
