import pytest

from shapes.designs.smiles import Smiles


class TestSmiles:
    @pytest.mark.parametrize(
        "smile",
        [
            "CC)C",  # ')' without '('
            "C[O-",  # '[' without ']'
            "1CC",  # starts with a digit
            "C=",  # bond symbol at the end
        ],
    )
    def test_get_molecule_rejects_malformed_smiles(self, smile: str):
        """A malformed SMILES string raises ValueError instead of exiting."""
        with pytest.raises(ValueError):
            Smiles(smile=smile, name="T").getMolecule(smile=smile, aname="T", addHatoms=True)
