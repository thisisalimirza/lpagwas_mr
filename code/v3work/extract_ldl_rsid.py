import pandas as pd, gzip
D="/workspace/lpa-horizon/v4build/data/"
g=pd.read_csv(D+"neale_ldl_gwsig_extract.tsv",sep="	")
rs=set(g.rsid.dropna().astype(str))
rows=[]
with gzip.open(D+"finngen_R12_I9_CHD.gz","rt") as f:
    hdr=f.readline().rstrip().split("	")
    ir=hdr.index("rsids")
    for line in f:
        p=line.rstrip().split("	")
        ids=p[ir].split(",")
        if any(i in rs for i in ids): rows.append(p)
fg=pd.DataFrame(rows,columns=hdr)
print("matched rsids",len(fg),"of",len(rs))
fg.to_csv(D+"finngen_R12_I9_CHD_ldl_gwsig_rsid.tsv",sep="	",index=False)
