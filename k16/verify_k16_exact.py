"""Final numerical certificate gate. This cannot pass before a full b16 result.
The branch maps/memo must come from the exact transport computations;
this rechecks root coverage, arithmetic, normalization and final valuation.
"""
from pathlib import Path
import subprocess,sys,json,math,re
root=Path(__file__).resolve().parent
maplog=root/'k16-combined-allmaps16.log'
numeric=root/'k16-combined-eval-b16.log'
memo=root/'k16-scaled.memo'
trans=root/'k16-scaled.memo.trans'
m=re.search(r'^FULL_COMBINED N=16 B=34 normalized_residue=(\d+) modulus=2\^16$',numeric.read_text(),re.M)
if not m:
    raise SystemExit('INCOMPLETE: no full16 residue; do not assert exact valuation.')
r=int(m.group(1));assert 0<=r<65536
combined=root/'verified-combined16.log'
combined.write_text(maplog.read_text()+'\n'+numeric.read_text())
audit=subprocess.check_output([sys.executable,str(root/'verify_combined_root_alt5.py'),str(combined),str(memo),str(trans),'--bits','16'],cwd=root,text=True)
a=json.loads(audit);assert a['unknown']==0 and a['branches']==15 and a['residue']==r
subprocess.run([sys.executable,str(root/'verify_uniform_orbits.py')],cwd=root,check=True)
v2=lambda x:(x&-x).bit_length()-1
fact=math.factorial(15)
assert v2(fact)==11
# E16=T16/2^34 and T16=15! S16. Recover S modulo 2^39
# by division by 2^11 and inversion of the odd part of 15!.
s=(r*(1<<23)*pow(fact>>11,-1,1<<39))%(1<<39)
out=dict(normalized_residue_mod_65536=r,T16_residue_mod_2pow50=r<<34,S16_residue_mod_2pow39=s,conjecture_n8=(r==32768),arithmetic_audit=a)
if r:out.update(v2_T16=34+v2(r),v2_S16=23+v2(r))
else:out.update(v2_T16_lower=50,v2_S16_lower=39)
print(json.dumps(out,indent=2))
