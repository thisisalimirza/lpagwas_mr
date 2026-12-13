import pandas as pd, gzip
D="/workspace/lpa-horizon/v4build/data/"
g=pd.read_csv(D+"neale_ldl_gwsig_extract.tsv",sep="	")
want=set(g.variant)
out=[]
with gzip.open(D+"neale_30780_ldl_raw.tsv.bgz","rt") as f:
    f.readline()
    for line in f:
        v=line.split("	",2)
        if v[0] in want: out.append((v[0],v[1]))
pd.DataFrame(out,columns=["variant","minor_allele"]).to_csv(D+"neale_ldl_gwsig_minor_allele.tsv",sep="	",index=False)
print(len(out))
