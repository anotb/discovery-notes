"""Exact per-surgeon earliest-deadline enumeration for the minimum displacement proof."""
from functools import lru_cache
from itertools import product
def delayed(instance, reference, new, max_shift=None, full=False):
    I=instance; R=reference; P={p['id']:p for p in I['patients']}
    sg=P[new]['surgeon_id']
    dates={a['id']:a['admission_day'] for a in R['patients']}
    cases=[P[a['id']] for a in R['patients'] if isinstance(a['admission_day'],int) and P[a['id']]['surgeon_id']==sg]
    cases.append(P[new]);D=I['days']-1
    adjusted=[]
    for p in cases:
        p=p.copy()
        if p['id']==new and full:p['surgery_due_day']=min(p.get('surgery_due_day',D),D+1-p['length_of_stay'])
        if p['id']!=new and max_shift is not None:
            early,late=max_shift if isinstance(max_shift,tuple) else (max_shift,max_shift)
            p['surgery_release_day']=max(p['surgery_release_day'],dates[p['id']]-early)
            p['surgery_due_day']=min(p.get('surgery_due_day',D),dates[p['id']]+late)
        adjusted.append(p)
    return dict(new=new,max_shift=max_shift,full_stay=full,**packing(I,sg,adjusted))

def packing(I,sg,cases):
    D=I['days']-1
    cases=sorted(cases,key=lambda p:(p.get('surgery_due_day',D),p['surgery_release_day'],p['id']))
    caps=next(x['max_surgery_time'] for x in I['surgeons'] if x['id']==sg)
    days=[i for i,c in enumerate(caps) if c]
    dur=sorted({p['surgery_duration'] for p in cases})
    specs={v:[i for i,p in enumerate(cases) if p['surgery_duration']==v] for v in dur}
    nb=len(cases)
    available={(d,v):sum(1<<k for k in specs[v] if cases[k]['surgery_release_day']<=d<=cases[k].get('surgery_due_day',D)) for d in days for v in dur}
    expired={d:sum(1<<k for k,p in enumerate(cases) if p.get('surgery_due_day',D)<d) for d in days}
    initial_slack=sum(caps)-sum(p['surgery_duration'] for p in cases)
    patterns={}
    for cap in set(caps):
        pats=[]
        for q in product(*(range(min(len(specs[v]),cap//v)+1) for v in dur)):
            unused=cap-sum(a*b for a,b in zip(q,dur))
            if 0<=unused<=initial_slack:pats.append((q,unused))
        patterns[cap]=pats
    @lru_cache(None)
    def dp(di,mask,slack):
        if di==len(days):return mask==0
        day=days[di]
        if mask&expired[day]:return False
        opt=[]
        for v in dur:
            subset=mask&available[day,v]
            # Bases appear in earliest-deadline order. Removing k jobs of
            # this duration can use the k earliest deadlines by exchange.
            states=[0];used=0
            while subset:
                bit=subset & -subset;used|=bit;states.append(used);subset-=bit
            opt.append(states)
        for counts,unspent in patterns[caps[day]]:
            if unspent>slack:continue
            if any(c>=len(s) for c,s in zip(counts,opt)):continue
            newmask=mask
            for cnt,states in zip(counts,opt):newmask^=states[cnt]
            if dp(di+1,newmask,slack-unspent):return True
        return False
    yes=dp(0,(1<<nb)-1,initial_slack)
    return dict(surgeon=sg,total_cases=nb,slack=initial_slack,feasible=yes,visited=dp.cache_info().currsize)
