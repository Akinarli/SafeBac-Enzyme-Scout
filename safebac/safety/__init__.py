"""V2 safety layer (genome-level pre-screening).

These modules parse the outputs of FastANI, RGI/CARD, VFDB and antiSMASH into conservative
WARNING statuses. They never produce a safety score and never assert that a strain is
"safe", "approved" or "pathogenic". Absence of a warning is not an approval.
"""
