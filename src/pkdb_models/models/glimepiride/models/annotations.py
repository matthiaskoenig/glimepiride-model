"""Annotations of the glimepiride models: the model and its species.

The compartments are the shared ones of `pkpdsim.annotations`.
"""

from pkpdsim.annotations import compartments
from sbmlutils.metadata import (
    BQB,
    BQM,
)

__all__ = ["compartments", "model", "species"]

model = [
    # model
    (BQM.IS, "biomodels.db/MODEL2510140001"),
    # taxonomy
    (BQB.HAS_TAXON, "taxonomy/9606"),  # human
    (BQB.HAS_TAXON, "snomedct/337915000"),  # human
    # modelling approach
    (BQB.HAS_PROPERTY, "mamo/MAMO_0000046"),  # ordinary differential equation model
    # biological process explained by model (GO/NCIT)
    (BQB.HAS_PROPERTY, "ncit/C29073"),  # glimepiride
    (BQB.HAS_PROPERTY, "ncit/C97936"),  # Sulfonylurea Antidiabetic Agent
    (BQB.HAS_PROPERTY, "ncit/C15299"),  # pharmacokinetics
    # model relevance to a particular area
    (BQB.HAS_PROPERTY, "ncit/C2985"),  # Diabetes Mellitus
    (BQB.HAS_PROPERTY, "ncit/C99532"),  # Diabetes Therapy
    # model reference
    (BQB.IS_DESCRIBED_BY, "doi/10.3389/fphar.2025.1686415"),
    (BQB.IS_DESCRIBED_BY, "doi/10.5281/physiome.28379193"),
    (BQB.IS_DESCRIBED_BY, "doi/10.5281/zenodo.14628700"),
]

species = {
    "glc": [  # glucose
        (BQB.IS, "chebi/CHEBI:4167"),
        (BQB.IS, "ncit/C2831"),
    ],
    "gli": [
        (BQB.IS, "chebi/CHEBI:5383"),
        (BQB.IS, "ncit/C29073"),
        (BQB.IS, "snomedct/386966003"),
        (BQB.IS, "pubchem.compound/3476"),
        (BQB.IS, "inchikey/WIGIZIANZCJQQY-UHFFFAOYSA-N"),
    ],
    "m1": [
        (BQB.IS, "chebi/CHEBI:180533"),
        (BQB.IS, "pubchem.compound/130939"),
        (BQB.IS, "inchikey/YUNQMQLWOOVHKI-UHFFFAOYSA-N"),
    ],
    "m2": [
        (BQB.IS, "pubchem.compound/10075365"),
        (BQB.IS, "inchikey/MMZLACCSCMGVHL-UHFFFAOYSA-N"),
    ],
    "m1_m2": [],
}
