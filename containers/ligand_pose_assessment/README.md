# Ligand Pose Assessment

Build on a test worker that already has Studio's `mn-openvs:local` image.

```bash
docker build -t mn-ligand-pose-assessment:openvs2 containers/ligand_pose_assessment
```

Select **Ligand Pose Assessment** under protein–ligand pose analysis, or use `analysis.ligand_pose_assessment` through the workflow API or MCP. Buried polar atoms are enabled by default. Enable **Torsion preferences (RDKit)** for per-bond results from RDKit's bundled experimental profiles. Both checks can run in one offline batch.

Rosetta uses the DAlphaBall-based `BuriedUnsatHbonds` filter in bound-minus-separated mode. It assigns ligand types from the selected pose's chemical graph and validates the atom mapping against the input coordinates. The receptor in this assessment consists of the protein chains.

The RDKit torsion check evaluates acyclic nonterminal heavy-atom single bonds. Each penalty is the ETKDGv2 potential at the measured dihedral minus the minimum of the same profile, in ETKDG potential units. The results include the matched rule, angle, preferred angles, coverage, and maximum penalty per pose. Bonds without a usable profile stay unmeasured. The analysis is report-only by default.

[RDKit torsion preferences](https://www.rdkit.org/docs/source/rdkit.Chem.rdDistGeom.html)
