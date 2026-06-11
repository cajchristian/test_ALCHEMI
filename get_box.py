from rdkit import Chem
from rdkit.Chem import AllChem
import subprocess
import os
from rdkit.Chem import Descriptors

N_T = 1500
smile = "CC1=C(C(C(=C(N1)C)C(=O)OC)C2=CC=CC=C2[N+](=O)[O-])C(=O)OC"
name = "NIF"

temp = 398.15
# pdb_path = "NIF_seeded.pdb"
d_ratio = 0.3
density = 1.271 #g/cm^3
mol = Chem.MolFromSmiles(smile)
mol = Chem.AddHs(mol)

if not os.path.exists("NIF_single.pdb"):
    AllChem.EmbedMolecule(mol, randomSeed=42)
    AllChem.UFFOptimizeMolecule(mol)
    Chem.MolToPDBFile(mol, "NIF_single.pdb")

#Molecular weight in g/mol
molecular_weight = Chem.Descriptors.MolWt(mol)
#Weight of one molecules in g/molecule
molecule_weight = molecular_weight/6.022e23
#Volume per molecule cm^3/molecule
volume_per_molecule = molecule_weight/density
volume_per_molecule /= d_ratio
volume = volume_per_molecule*N_T
box_length = volume ** (1/3) * 1e8 #angstroms

packmol_script = f"""
add_amber_ter
tolerance 2.0
output NIF_box.pdb
filetype pdb
pbc {box_length} {box_length} {box_length}
structure NIF_single.pdb
    number {N_T}
end structure
        """
with open(f"packmol.inp", "w") as f:
        f.write(packmol_script)

packmol_cmd = f"packmol < packmol.inp"
subprocess.run(packmol_cmd, shell=True, check=True)

pdb_path = "NIF_box.pdb"