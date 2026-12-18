from fastmcp import FastMCP
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, Crippen
import sys

mcp = FastMCP("chemistry-harness")

def parse_smiles(smiles: str):
    if not smiles.strip() or len(smiles) > 10000:
        raise ValueError("Invalid SMILES length")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError("Invalid SMILES")
    return mol

@mcp.tool
def validate_smiles(smiles: str) -> bool:
    """Check whether SMILES is valid."""
    try:
        parse_smiles(smiles)
        return True
    except ValueError:
        return False

@mcp.tool
def canonicalize_smiles(smiles: str) -> str:
    """Convert to canonical isomeric SMILES."""
    mol = parse_smiles(smiles)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

@mcp.tool
def get_formula(smiles: str) -> str:
    """Calculate molecular formula."""
    mol = parse_smiles(smiles)
    return rdMolDescriptors.CalcMolFormula(mol)

@mcp.tool
def get_molecular_weight(smiles: str) -> float:
    """Calculate average molecular weight in g/mol."""
    mol = parse_smiles(smiles)
    return round(Descriptors.MolWt(mol), 4)

@mcp.tool
def get_logp(smiles: str) -> float:
    """Calculate RDKit Crippen LogP."""
    mol = parse_smiles(smiles)
    return round(Crippen.MolLogP(mol), 4)

@mcp.tool
def get_tpsa(smiles: str) -> float:
    """Calculate TPSA in square angstroms."""
    mol = parse_smiles(smiles)
    return round(rdMolDescriptors.CalcTPSA(mol), 4)

@mcp.tool
def get_hbd(smiles: str) -> int:
    """Calculate hydrogen bond donor count."""
    mol = parse_smiles(smiles)
    return rdMolDescriptors.CalcNumHBD(mol)

@mcp.tool
def get_hba(smiles: str) -> int:
    """Calculate hydrogen bond acceptor count."""
    mol = parse_smiles(smiles)
    return rdMolDescriptors.CalcNumHBA(mol)

@mcp.tool
def smiles_to_inchi(smiles: str) -> str:
    """Convert SMILES to InChI."""
    mol = parse_smiles(smiles)
    return Chem.MolToInchi(mol)

@mcp.tool
def inchi_to_inchikey(inchi: str) -> str:
    """Convert InChI to InChIKey."""
    if not inchi.startswith("InChI=") or len(inchi) > 10000:
        raise ValueError("Invalid InChI")
    key = Chem.InchiToInchiKey(inchi)
    if not key:
        raise ValueError("InChIKey conversion failed")
    return key

if __name__ == "__main__":
    if "--http" in sys.argv:
        mcp.run(transport="http", host="127.0.0.1", port=8765)
    else:
        mcp.run(transport="stdio")
