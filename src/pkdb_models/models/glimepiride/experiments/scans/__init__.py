"""Parameter scans of the glimepiride model."""

from .scan_bodyweight import GlimepirideBodyweightScan
from .scan_cirrhosis import GlimepirideCirrhosisScan
from .scan_crcl import GlimepirideCrClScan
from .scan_dose import GlimepirideDoseScan
from .scan_parameters import GlimepirideParameterScan

__all__ = [
    "GlimepirideBodyweightScan",
    "GlimepirideCirrhosisScan",
    "GlimepirideCrClScan",
    "GlimepirideDoseScan",
    "GlimepirideParameterScan",
]
