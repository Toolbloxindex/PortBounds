from score_return import *
def score_nist():
    t=time.process_time()
    seen=set();tot=Counter();files_pos=Counter();by_load={};best={}
    with zipfile.ZipFile(cache/"nist.zip") as z,open("return_nist.jsonl","x") as out:
        names=sorted(n for n in z.namelist() if n.lower().endswith(".s2p"))
        for n in names:
            record=dict(group="nist",name=n)
            tot.update(files=1)
            raw=z.read(n)
            try:f,S,meta=read(raw)
            except Exception as e:
                tot.update(errors=1)
                record["error"]=type(e).__name__+" "+str(e)
                print("ERR",n,record["error"])
            else:
                h=hashlib.sha256(np.column_stack([f,S.reshape(-1,4).real,S.reshape(-1,4).imag]).astype("<f8").tobytes()).hexdigest()
                dup=h in seen
                seen.add(h)
                tot.update(duplicates=int(dup))
                c,cells,examples=analyze(f,S,meta)
                record.update(sha256=hashlib.sha256(raw).hexdigest(),duplicate=dup,meta=meta,counts=c,cells=cells,examples=examples)
                tot.update(c)
                if not dup:files_pos.update({k:1 for k,v in c.items() if v>0})
                for k,v in cells.items():by_load.setdefault(k,Counter()).update(v)
                for ex in examples:
                    k=ex["case"]
                    if k not in best or ex["minimum_db_margin"]>best[k]["minimum_db_margin"]:best[k]=dict(name=n,**ex)
            print(json.dumps(record,separators=(",",":"),allow_nan=False),file=out)
    print("counts",json.dumps(tot));print("files",json.dumps(files_pos));print("loads",json.dumps(by_load));print("examples",json.dumps(best))
    print("CPU",round(time.process_time()-t,3))
if __name__=="__main__":
    assert __debug__
    score_nist()
