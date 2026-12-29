"""Capture fixed original Fortran ray-tracing images with strict raster/count checks."""
import hashlib, json, pathlib, re, subprocess, sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
FIXTURES=[("zero-equator",0,90,16),("spin-sixty",0.9375,60,16),("spin-equator",0.9375,90,16),("zero-equator-fine",0,90,32)]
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
 (out/"capture.json").write_text(json.dumps({"schema":"umbra-shadow-pages-v1","source":source,
                             "benchmark":benchmark.stdout.strip(),"fixtures":cases},sort_keys=True,indent=2)+"\n")
if __name__=="__main__":main()
