from pathlib import Path
import zipfile,hashlib,collections,json
cache=Path(__file__).parent/"cache"
def chosen(k):
    z=zipfile.ZipFile(cache/f"avx{k}.zip")
    names=[n for n in z.namelist()if n.lower().endswith(".s2p")]
    eligible=sorted(names,key=lambda n:hashlib.sha256(("audit21/"+n).encode()).hexdigest())[:10]
    return z,len(names),eligible
if __name__=="__main__":
    for k in range(5):
        z,m,names=chosen(k)
        headers=collections.Counter()
        for name in names:
            with z.open(name) as f:
                h=next((x for x in f if x.strip().startswith(b"#")),None)
                v=(h.decode("latin1").split("!")[0].strip() if h else "none")
                headers.update([v])
        print(k,m,dict(headers),names)
