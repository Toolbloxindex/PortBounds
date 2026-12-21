from pathlib import Path
import csv,hashlib
base=Path(__file__).parent
def main():
    seen=0;missing=0
    for r in csv.DictReader((base/"sources.csv").open()):
        p=base/"cache"/r["key"]
        if not p.exists():
            print("optional input absent",p.name)
            missing+=1
            continue
        if p.stat().st_size!=int(r["size"]) or hashlib.sha256(p.read_bytes()).hexdigest()!=r["sha256"]:raise ValueError("source mismatch "+p.name)
        seen+=1
    print("verified",seen,"optional inputs absent",missing)
if __name__=="__main__":main()
