"""Geometric contacts for top Vina pose; distance alone does not prove a H bond."""
from pathlib import Path
import numpy as np
root=Path(__file__).parent/'rutin_docking'
def parse(path,first_model=False):
 out=[]
 for line in path.read_text().splitlines():
  if first_model and line.startswith('ENDMDL'):break
  if not line.startswith(('ATOM  ','HETATM')):continue
  atom=line[12:16].strip();res=line[17:20].strip();chain=line[21:22].strip();num=line[22:26].strip()
  xyz=np.array([float(line[i:i+8]) for i in (30,38,46)])
  typ=line.split()[-1]
  if typ=='HD':continue
  out.append((atom,res,chain,num,xyz,typ))
 return out
for rec,lig in (('6VGL','rutin'),('6VGL','RXT'),('1A9U','rutin'),('1A9U','SB2')):
 prot=parse(root/f'{rec}.pdbqt');drug=parse(root/f'{rec}_{lig}_out.pdbqt',True)
 print(rec,lig,'pose centroid',np.mean([a[4] for a in drug],axis=0))
 contacts={}; hetero=[]
 for da in drug:
  for pa in prot:
   dist=np.linalg.norm(da[4]-pa[4])
   key=f'{pa[1]} {pa[2]}{pa[3]}'
   if dist<4.0:contacts[key]=min(contacts.get(key,99),dist)
   if da[5][0] in 'NO' and pa[5][0] in 'NO' and dist<3.5:
    hetero.append((round(dist,2),key,da[0],pa[0]))
 print(rec,lig,'<4A residues',sorted((k,round(v,2)) for k,v in contacts.items()))
 print('  hetero proximity <3.5A',sorted(hetero)[:15])
