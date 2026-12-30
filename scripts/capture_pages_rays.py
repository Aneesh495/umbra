"""Capture original native ray masks and reference-cell spectral CSV fixtures."""
import csv, hashlib, json, math, pathlib, re, subprocess, sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
FIXTURES=[("zero-equator",0,90,16),("spin-sixty",0.9375,60,16),("spin-equator",0.9375,90,16),("zero-equator-fine",0,90,32)]
def spectral_cases(cli):
 cases = []
 for rule in ("gl", "lgl"):
  for order in range(0 if rule == "gl" else 1, 17):
   for power in range(order + 1):
    raw = subprocess.run([str(cli), "spectral", rule, str(order), str(power)],
                         check=True, capture_output=True, text=True, timeout=10).stdout
    rows = list(csv.reader(raw.splitlines()))
    n = order + 1
    assert rows[0] == ["spectral-v1", rule, str(order), str(power)]
    assert len(rows) == 1 + n + 17
    nodes, evaluations = [], []
    for i, row in enumerate(rows[1:n+1]):
     assert row[:2] == ["node", str(i)] and len(row) == 7
     x, w, value, derivative, coefficient = map(float, row[2:])
     assert all(map(math.isfinite, (x, w, value, derivative, coefficient)))
     assert -1 <= x <= 1 and w > 0 and abs(value - x**power) < 1e-13
     assert abs(derivative - (power*x**(power-1) if power else 0)) < 2e-10
     nodes.append([i, x, w, value, derivative, coefficient])
    assert all(a[1] < b[1] for a, b in zip(nodes, nodes[1:]))
    assert abs(sum(r[2] for r in nodes) - 2) < 2e-13
    integral = sum(r[2]*r[3] for r in nodes)
    assert abs(integral - (0 if power % 2 else 2/(power+1))) < 2e-13
    for i, row in enumerate(rows[n+1:]):
     assert row[:2] == ["eval", str(i)] and len(row) == 4
     x, value = map(float, row[2:])
     assert math.isfinite(value) and abs(x - (-1+i/8)) < 1e-14
     assert abs(value - x**power) < 2e-11
     evaluations.append([i, x, value])
    cases.append({"rule":rule, "order":order, "power":power,
                  "nodes":nodes, "evaluations":evaluations, "csv":raw})
 assert len(cases) == 305
 print("Native spectral Pages capture: 305 checked CLI cases")
 return cases

def main():
 source,destination=sys.argv[1:]
 out=pathlib.Path(destination).resolve()
 cli=ROOT/"bin/umbra"
 benchmark=subprocess.run([str(cli),"benchmark","shadow"],check=True,capture_output=True,text=True,timeout=120)
 assert "PASS: Schwarzschild shadow radius within tolerance" in benchmark.stdout
 cases=[]
 for name,spin,inc,res in FIXTURES:
  image=out/(name+".ppm")
  r=subprocess.run([str(cli),"raytrace","--spin",str(spin),"--inc",str(inc),"--res",str(res),"--fov","20","--out",str(image)],
                   check=True,capture_output=True,text=True,timeout=180)
  lines=image.read_text().split()
  assert lines[:4]==["P3",str(res),str(res),"255"] and len(lines)==4+3*res*res
  values=list(map(int,lines[4:]))
  pixels=[]
  for i in range(0,len(values),3):
   triplet=values[i:i+3]
   assert triplet[0]==triplet[1]==triplet[2] and triplet[0] in (0,255)
   pixels.append(triplet[0])
  m=re.search(r"Captured (\d+) / (\d+) rays",r.stdout)
  assert m and int(m[2])==res*res and int(m[1])==pixels.count(0) and 0<int(m[1])<res*res,(name,r.stdout)
  cases.append({"id":name,"spin":spin,"inclination":inc,"resolution":res,"captured":int(m[1]),"pixels":pixels,
                "file":image.name,"sha256":hashlib.sha256(image.read_bytes()).hexdigest()})
 (out/"capture.json").write_text(json.dumps({"schema":"umbra-shadow-pages-v2","source":source,
                             "benchmark":benchmark.stdout.strip(),"fixtures":cases,"spectral":spectral_cases(cli)},sort_keys=True,separators=(',', ':'))+"\n")
if __name__=="__main__":main()
