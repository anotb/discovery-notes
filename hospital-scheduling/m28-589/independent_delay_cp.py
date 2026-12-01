"""Independent one-hot integer scheduling model for the s3 maximum-delay lower bound."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from ortools.sat.python import cp_model
import ortools


def test(data, ref, delay, positive_control=False):
    dates = {p["id"]:p["admission_day"] for p in ref["patients"]}
    patients = [p for p in data["patients"] if p["surgeon_id"] == "s3"
                and (isinstance(dates[p["id"]],int) or p["id"]=="p297")]
    cap = next(s["max_surgery_time"] for s in data["surgeons"] if s["id"]=="s3")
    assert len(patients)==59 and sum(cap)==sum(p["surgery_duration"] for p in patients)==8160
    terms = defaultdict(list)
    model = cp_model.CpModel()
    variables = {}
    for p in patients:
        q = p["id"]
        first = p["surgery_release_day"]
        last = p.get("surgery_due_day",data["days"]-1)
        if q!="p297":
            last = min(last,dates[q]+delay)
            if positive_control:
                first = max(first,dates[q]-delay)
        elif positive_control:
            last = min(last,data["days"]-p["length_of_stay"])
        choice = {}
        for d in range(first,last+1):
            if cap[d]<p["surgery_duration"]:
                continue
            x=model.new_bool_var(f"{q}_{d}")
            choice[d]=x
            terms[d].append(p["surgery_duration"]*x)
        model.add(sum(choice.values())==1)
        variables[q]=choice
    for d, bound in enumerate(cap):
        model.add(sum(terms[d])<=bound)
    solver=cp_model.CpSolver()
    solver.parameters.num_search_workers=1
    solver.parameters.max_time_in_seconds=40
    status=solver.solve(model)
    report=dict(delay=delay,positive_control=positive_control,status=solver.status_name(status),
                jobs=len(patients),eligible_job_day_pairs=sum(map(len,variables.values())),
                branches=solver.num_branches,conflicts=solver.num_conflicts,seconds=solver.wall_time)
    if positive_control:
        assert status in (cp_model.OPTIMAL,cp_model.FEASIBLE)
        solution={q:next(d for d,x in opts.items() if solver.value(x)) for q,opts in variables.items()}
        for d in range(len(cap)):
            assert sum(p["surgery_duration"] for p in patients if solution[p["id"]]==d)==cap[d]
        assert max(solution[q]-dates[q] for q in solution if q!="p297")==5
        assert solution["p297"]+next(p["length_of_stay"] for p in patients if p["id"]=="p297")<=len(cap)
        report["s3_dates"]=solution
    else:
        assert status==cp_model.INFEASIBLE, report
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path,nargs="?")
    parser.add_argument("reference",type=Path,nargs="?")
    args=parser.parse_args()
    if args.instance and args.reference:
        data=json.loads(args.instance.read_bytes())
        ref=json.loads(args.reference.read_bytes())
    elif args.instance or args.reference:
        parser.error("Supply both input paths, or omit both for the bundled inputs.")
    else:
        from verify import read_inputs
        data,ref=map(json.loads,read_inputs())
    print(json.dumps(dict(ortools=ortools.__version__,cases=[test(data,ref,4),test(data,ref,5,True)]),indent=2))
