"""Container entry point for one Studio OpenGBSA calculation."""

from pathlib import Path


def prepare_openmm_bond_types(system_path: Path) -> None:
    from openmm import HarmonicBondForce, XmlSerializer

    system = XmlSerializer.deserialize(system_path.read_text())
    parameterized = set()
    bond_forces = [force for force in system.getForces() if isinstance(force, HarmonicBondForce)]
    for force in bond_forces:
        for index in range(force.getNumBonds()):
            first, second, _, _ = force.getBondParameters(index)
            parameterized.add(tuple(sorted((first, second))))
    bookkeeping = bond_forces[0] if bond_forces else HarmonicBondForce()
    for index in range(system.getNumConstraints()):
        first, second, distance = system.getConstraintParameters(index)
        pair = tuple(sorted((first, second)))
        if pair not in parameterized:
            # OpenGBSA builds the topology from bonds and constraints. A
            # constraint without an explicit bond contributes zero bond energy.
            bookkeeping.addBond(first, second, distance, 0.0)
            parameterized.add(pair)
    if not bond_forces and bookkeeping.getNumBonds():
        system.addForce(bookkeeping)
    system_path.write_text(XmlSerializer.serialize(system))


def main() -> None:
    from mmgbsa.runner import MMGBSARunner

    system_path = Path("/work/artifacts/input/system.xml")
    if system_path.is_file():
        prepare_openmm_bond_types(system_path)
    runner = MMGBSARunner("/work/artifacts/input/opengbsa.yaml", output_dir="/work/artifacts/opengbsa")
    if not runner.run_analysis():
        raise SystemExit("OpenGBSA did not return binding enthalpy results.")


if __name__ == "__main__":
    main()
