import torch
from rdkit import Chem
from nvalchemi.data import AtomicData, Batch

pdb_path = 'NIF_box.pdb'
mol = Chem.MolFromPDBFile(pdb_path, removeHs=False)

atomic_numbers = torch.tensor(
    [atom.GetAtomicNum() for atom in mol.GetAtoms()], 
    dtype=torch.long
)

positions = torch.tensor(
    mol.GetConformer().GetPositions(), 
    dtype=torch.float32
)

bonds_src, bonds_dst = [], []
for bond in mol.GetBonds():
    i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    bonds_src.extend([i, j])
    bonds_dst.extend([j, i])

edge_index = torch.tensor([bonds_src, bonds_dst], dtype=torch.long)

nifedipine_data = AtomicData(
    pos=positions,
    z=atomic_numbers,
    edge_index=edge_index
)

nifedipine_data = nifedipine_data.to("cuda")
batch = Batch.from_data_list([nifedipine_data])