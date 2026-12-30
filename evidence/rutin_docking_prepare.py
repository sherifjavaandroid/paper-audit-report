"""Prepare exploratory Vina inputs for JAK2 and p38α, not a target assay."""
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

root=Path(__file__).parent/'rutin_docking';root.mkdir(exist_ok=True)
smiles='C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H]([C@@H](O2)OC3=C(OC4=CC(=CC(=C4C3=O)O)O)C5=CC(=C(C=C5)O)O)O)O)O)O)O)O'
mol=Chem.AddHs(Chem.MolFromSmiles(smiles));p=AllChem.ETKDGv3();p.randomSeed=7
print('rutin embed',AllChem.EmbedMolecule(mol,p));AllChem.MMFFOptimizeMolecule(mol,maxIters=500)
w=Chem.SDWriter(str(root/'rutin.sdf'));w.write(mol);w.close()
for pdb,chain,code in [('6VGL','D','RXT'),('1A9U','A','SB2')]:
 path=Path(__file__).parent/f'{pdb}.pdb'; lines=path.read_text().splitlines()
 protein=[l for l in lines if l.startswith('ATOM  ') and l[21]==chain]
 (root/f'{pdb}_receptor.pdb').write_text('\n'.join(protein)+'\nEND\n')
 lig=[l for l in lines if l.startswith('HETATM') and l[17:20]==code and l[21]==chain]
 xyz=np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in lig])
 print(pdb,'protein_atoms',len(protein),'ligand_atoms',len(lig),'centroid',xyz.mean(0),'bounding box',xyz.max(0)-xyz.min(0))
 s=urlopen(f'https://files.rcsb.org/ligands/view/{code}_ideal.sdf').read()
 (root/f'{code}_ideal.sdf').write_bytes(s)
