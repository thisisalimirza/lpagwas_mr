
import sys,glob
from PIL import Image
files=sorted(glob.glob(sys.argv[1]+"/p-*.png")); per=int(sys.argv[2]); cols=int(sys.argv[3])
for gi in range(0,len(files),per):
    ims=[Image.open(f) for f in files[gi:gi+per]]; w=max(i.width for i in ims); h=max(i.height for i in ims)
    rows=(len(ims)+cols-1)//cols; M=Image.new("RGB",(cols*w,rows*h),"white")
    for k,im in enumerate(ims): M.paste(im,((k%cols)*w,(k//cols)*h))
    M.save(sys.argv[1]+f"/m{gi//per+1}.png")
print("ok")
