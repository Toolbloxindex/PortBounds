"""Optional off-screen check. Requires Python and a local Node.js executable."""
import json
import math
from pathlib import Path
import subprocess

from interpolate import passing, violating, reflection
from check_localization import localized

JS = r"""
const fs = require('fs');
const vm = require('vm');
const source = fs.readFileSync('viewer.html','utf8').split('<script>')[1].split('</script>')[0];
const elements = {};
function element(){
    return {
        value:0, textContent:'', innerHTML:'', children:[], hidden:false, checked:false,
        append(x){this.children.push(x);},
        replaceChildren(){this.children=[];},
        setAttribute(k,v){this[k]=v;},
        getBoundingClientRect(){return {width:960,left:0};}
    };
}
const document={
    getElementById(k){if(!(k in elements))elements[k]=element();return elements[k];},
    createElement(tag){return element();}
};
const code=source+'\n'+String.raw`
function verify(b){if(!b)throw Error('assertion failed')}
function valid(){
    const html=$("plot").innerHTML;
    verify(html.includes("<path")&&!/NaN|undefined|Infinity/.test(html));
}
valid();
verify($("two").textContent==="0.250000");
$("picks").children[1].onclick();
verify($("one").textContent===$("two").textContent);
$("plot").onclick({clientX:724});
verify(Math.abs(focusX-3)<1e-14);
$("pole").onclick();
verify($("two").textContent==="0.562500");
for(const p of [2,8,24]){
    $("power").value=String(p);
    $("power").oninput();
    $("zoom").checked=true;
    $("zoom").onchange();
    $("picks").children[2].onclick();
    verify(Number($("two").textContent)<.1);
    valid();
    $("freq").value="50000";
    $("freq").oninput();
    verify($("two").textContent==="0.562500");
    $("zoom").checked=false;
    $("zoom").onchange();
    valid();
}
$("pair").onclick();
valid();
const data=[];
for(let i=0;i<=512;i++){
    const x=i/128;
    data.push([x,fourier2(x,6),fourier2(x,12),narrow2(x,0.25)]);
}
for(const p of [2,8,24]){
    const eta=2**(-p);
    for(let i=-16;i<=16;i++)data.push([3+i*eta/8,p,narrow2(3+i*eta/8,eta)]);
}
JSON.stringify(data)
`;
process.stdout.write(vm.runInNewContext(code,{document},{timeout:10000}));
"""


def main():
    run = subprocess.run(["node","--v8-pool-size=1","-e",JS], check=True,
                         capture_output=True, text=True, timeout=30,
                         cwd=Path(__file__).parent)
    maximum = 0.0
    count = 0
    for row in json.loads(run.stdout):
        if len(row)==4:
            x,a,b,c = row
            checks = [(a,passing(x)),(b,violating(x)),(c,localized(x,.25))]
        else:
            x,p,c = row
            checks = [(c,localized(x,2**(-p)))]
        for scalar,matrix in checks:
            diff = abs(scalar-abs(reflection(matrix))**2)
            assert math.isfinite(diff)
            maximum = max(maximum,diff)
            count += 1
    assert maximum < 2e-12
    print("viewer control events and finite SVG values passed")
    print("independent scalar-to-matrix comparisons",count,"maximum absolute error",maximum)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
