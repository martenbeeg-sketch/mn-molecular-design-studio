"""Supported settings for the Studio protein–ligand MD adapters."""

OPENMM_PREPARATION_PROTOCOLS = {
    "current_staged": "Standard staged",
    "roe_brooks_2020": "Roe–Brooks · density plateau",
}
AMBER_ENGINES = {"openmm": "OpenMM", "gromacs": "GROMACS"}
AMBER_PROTEIN_FORCE_FIELDS = ("ff14SB", "ff19SB", "ff15ipq", "ff03.r1")
WATER_MODELS = {"tip3p": "TIP3P", "opc": "OPC", "spce": "SPC/E", "tip4pew": "TIP4P-Ew"}
SOLVENT_BOXES = {
    "dodecahedron": "Dodecahedron",
    "octahedron": "Octahedron",
    "cube": "Cube",
}
LIGAND_CHARGES = {"gasteiger": "Gasteiger", "am1bcc": "AM1-BCC"}
