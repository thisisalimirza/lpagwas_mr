# Copy the code into work/ with absolute paths set, unpack the bundled extracts and check their SHA-256 sums.
import sys, os, gzip, shutil, glob, hashlib
K,W=sys.argv[1],sys.argv[2]
for sub in ["analysis","v3work"]:
    for f in glob.glob(os.path.join(K,"code",sub,"*.py")):
        open(os.path.join(W,sub,os.path.basename(f)),"w").write(open(f).read().replace("__ROOT__/",W+"/"))
for f in glob.glob(os.path.join(K,"data","*.tsv.gz")):
    b=os.path.basename(f)
    if b.endswith(".h.tsv.gz"): shutil.copy2(f,os.path.join(W,"data",b)); continue
    with gzip.open(f,"rb") as a, open(os.path.join(W,"data",b[:-3]),"wb") as o: shutil.copyfileobj(a,o)
for f in glob.glob(os.path.join(K,"data","ld","*")): shutil.copy2(f,os.path.join(W,"data","ld"))
for f in glob.glob(os.path.join(K,"data","*.json")): shutil.copy2(f,os.path.join(W,"v3work","locked"))
bad=0
for line in open(os.path.join(K,"data","SHA256SUMS.txt")):
    h,n=line.split()
    if hashlib.sha256(open(os.path.join(W,"data",n),"rb").read()).hexdigest()!=h: print("checksum mismatch",n); bad+=1
print("extracts unpacked; checksum mismatches:",bad)
sys.exit(1 if bad else 0)
