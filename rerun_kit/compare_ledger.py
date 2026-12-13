# Compare a rerun ledger with the expected ledger, claim by claim. Numbers may differ only by one unit in the last printed decimal.
import sys, csv, re
exp={r[0]:r[1] for r in list(csv.reader(open(sys.argv[1])))[1:]}
got={r[0]:r[1] for r in list(csv.reader(open(sys.argv[2])))[1:]}
num=re.compile(r"-?\d+(?:\.\d+)?(?:e-?\d+)?")
def close(a,b):
    na,nb=num.findall(a),num.findall(b)
    if num.sub("#",a)!=num.sub("#",b) or len(na)!=len(nb): return False
    for x,y in zip(na,nb):
        if x==y: continue
        dec=len(x.split(".")[1]) if "." in x and "e" not in x else 0
        if abs(float(x)-float(y))>1.0001*10**(-dec): return False
    return True
exact=near=0; fails=[]
for k,v in exp.items():
    if k not in got: fails.append((k,v,"MISSING")); continue
    if got[k]==v: exact+=1
    elif close(v,got[k]): near+=1
    else: fails.append((k,v,got[k]))
for k,v,g in fails: print("FAIL  "+k+"\n      expected: "+v+"\n      got:      "+g)
print("\n%d exact, %d within last-digit rounding, %d failed, of %d ledger numbers" % (exact,near,len(fails),len(exp)))
print("RESULT: PASS" if not fails else "RESULT: FAIL")
sys.exit(1 if fails else 0)
