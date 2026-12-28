from __future__ import annotations

import io
from functools import lru_cache


@lru_cache(maxsize=512)
def render_structure_png(structure: str, width: int = 320, height: int = 180) -> bytes:
    """Render a real 2D chemical structure with RDKit and cache the PNG bytes."""
    structure = str(structure or "").strip()
    if not structure:
        raise ValueError("A SMILES or InChI structure is required")
    width = max(120, min(1200, int(width)))
    height = max(100, min(900, int(height)))

    from rdkit import Chem
    from rdkit.Chem import Draw, rdDepictor

    if structure.startswith("InChI=") and hasattr(Chem, "MolFromInchi"):
        molecule = Chem.MolFromInchi(structure)
    else:
        molecule = Chem.MolFromSmiles(structure)
    if molecule is None:
        raise ValueError("Unable to parse structure string")
    try:
        rdDepictor.Compute2DCoords(molecule)
    except Exception:
        pass

    image = Draw.MolToImage(molecule, size=(width, height))
    buffer = io.BytesIO()
    image.save(buffer, format="PNG")
    return buffer.getvalue()


__all__ = ["render_structure_png"]
