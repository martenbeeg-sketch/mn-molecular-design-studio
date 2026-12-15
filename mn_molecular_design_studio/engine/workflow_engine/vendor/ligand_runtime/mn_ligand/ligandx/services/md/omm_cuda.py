"""Select the ColabFold CUDA nonbonded force for an OpenMM simulation."""


def activate_nonbonded(system) -> None:
    import omm_openmm
    from openmm import NonbondedForce

    sources = [(index, force) for index, force in enumerate(system.getForces())
               if isinstance(force, NonbondedForce)]
    if not sources:
        raise ValueError("OMM CUDA needs an OpenMM NonbondedForce.")
    for index, force in reversed(sources):
        replacement = omm_openmm.NonbondedForce(force)
        replacement.setForceGroup(force.getForceGroup())
        system.removeForce(index)
        system.addForce(replacement)
