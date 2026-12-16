"""Tamarind-style input page for the RFD4-Proteina generator."""
from __future__ import annotations

import shutil
import uuid
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.studio_layout import render_tool_header

from mn_molecular_design_studio.dataset_structure_input import register_example, select_dataset_files

from mn_molecular_design_studio import rfd4_proteina_input as inputs
from mn_molecular_design_studio.auth import user_input_root
from mn_molecular_design_studio.rfd4_settings_ui import (
    render_condition_spec, render_design_task, render_input_method, render_length_limits, render_pills as _pills,
)
from mn_molecular_design_studio.target_editor import render_saved_protein_source, render_target_editor, render_target_source
from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import (
    StructureVisualization,
    molstar_custom_component,
)


EXAMPLE_SPEC = """# Protein binder condition spec. Upload target.cif below.
pd_l1_binder:
  input: target.cif
  contig: \"60-120, /0, A17-131\"
  conditions:
    C_CRDGRP:
      1:
        - select: \"sel('A/*/*/[N,CA,C,O]')\"
    C_SEQ:
      true:
        - select: \"sel('A')\"
    C_HOT:
      true:
        - select: \"sel('A/*/[56,115,123]')\"
"""

PREVIEW_TASKS = {
    "idr_peptide_binder": {
        "label": "IDR Peptide Binder (experimental)",
        "description": "Co-generate a binder and a sequence-fixed, coordinate-unconditioned IDR target.",
    },
}


def _load_example_inputs(example: str, owner_id: str) -> None:
    # The callback runs before the next render. Clear stale widget state first
    # so this example replaces prior choices instead of only changing defaults.
    for key in list(st.session_state):
        if key.startswith('rfd4-') and not key.endswith('-project-id'):
            del st.session_state[key]

    if example == "pd_l1_binder":
        task, input_mode = "protein_binder", "guided_binder"
        example_target = Path(__file__).resolve().parent / "assets" / "proteina_complexa" / "PD-L1.pdb"
        stored_target = user_input_root(owner_id) / "rfd4-proteina" / "PD-L1.pdb"
        stored_target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(example_target, stored_target)
        register_example(stored_target, owner_id)
        from mn_molecular_design_studio.design_validation import read_structure, protein_chains

        residues_by_chain = protein_chains(read_structure(stored_target))
        chain = "A" if "A" in residues_by_chain else next(iter(residues_by_chain), None)
        if chain is None:
            raise ValueError("The bundled PD-L1 example contains no protein chain.")
        available = {residue.id[1] for residue in residues_by_chain[chain]}
        hotspot_numbers = (40, 99, 107) if chain == "A" else ()
        hotspots = ",".join(f"{chain}{number}" for number in hotspot_numbers if number in available)
        st.session_state.update({
            "rfd4-task-pills": task,
            "rfd4-input-mode-pills-protein_binder": input_mode,
            "rfd4-target-format": "PDB",
            "rfd4-target-pdb-code": "5O45",
            "rfd4-target-fetched-target": str(stored_target),
            "rfd4-target-fetched-target-name": "PD-L1",
            "rfd4-target-trim": False,
            "rfd4-target-view": False,
            "rfd4-target-chains-protein_binder": [chain],
            "rfd4-min-protein_binder": 60,
            "rfd4-max-protein_binder": 120,
            "rfd4-hotspots-protein_binder": hotspots,
            "rfd4-job-name": f"rfd4-proteina-example-{uuid.uuid4().hex[:5]}",
            "rfd4-count": 8,
            "rfd4-batch-size": 1,
            "rfd4-cpu-cores": 8,
            "rfd4-compile-model": False,
            "rfd4-prioritize": False,
        })
        notice = "PD-L1 example loaded: target structure, chain, hotspots, and design settings are filled. Review the inputs before continuing."
    else:
        task, input_mode = "unconditional", "unconditional"
        st.session_state.update({
            "rfd4-task-pills": task,
            "rfd4-input-mode-pills-unconditional": input_mode,
            "rfd4-job-name": "rfdiffusion4-unconditional-example",
            "rfd4-count": 1,
            "rfd4-min-unconditional": 100,
            "rfd4-max-unconditional": 100,
            "rfd4-batch-size": 1,
            "rfd4-cpu-cores": 8,
            "rfd4-compile-model": False,
            "rfd4-prioritize": False,
        })
        notice = "Unconditional monomer example loaded. Choose a project before submitting."

    st.session_state["rfd4-example-loaded-notice"] = notice


def render_setup(schema: dict, *, owner_id: str, project_selector, submit, folding=False, cuda=False, generation_only=False) -> None:
    with st.container(key="rfd4-surface"):
        _render_content(schema, owner_id=owner_id, project_selector=project_selector, submit=submit,
                        folding=folding, cuda=cuda, generation_only=generation_only)


def _remove_object(key,index):
    count=st.session_state.get(key+'-rows',0)
    for j in range(index,count-1):
        for suffix in ('low','high','type','atoms','aa','probability'):
            nxt=f'{key}-{j+1}-{suffix}'
            if nxt in st.session_state:st.session_state[f'{key}-{j}-{suffix}']=st.session_state[nxt]
    st.session_state[key+'-rows']=max(0,count-1)


def _objects(label, key, kind="range", *, initial=()):
    st.markdown(f'**{label}**')
    if kind == "favor":
        initial = [{"amino_acid": aa, "probability": probability} for aa, probability in dict(initial).items()]
    count_key = key + "-rows"
    st.session_state.setdefault(count_key, len(initial))
    values=[]
    for i in range(st.session_state[count_key]):
        row = initial[i] if i < len(initial) else {}
        with st.container(border=True):
            if kind=='range':
                a,b=st.columns(2)
                maximum=40 if 'cdr' in key else 1024
                low=a.number_input('Lower Bound',min_value=1,max_value=maximum,value=row.get("lower_bound"),key=f'{key}-{i}-low')
                high=b.number_input('Upper Bound',min_value=1,max_value=maximum,value=row.get("upper_bound"),key=f'{key}-{i}-high')
                if low is not None or high is not None: values.append({'lower_bound':low if low is not None else high,'upper_bound':high if high is not None else low})
            elif kind=='interaction':
                interactions = list(inputs.LIGAND_INTERACTIONS)
                interaction=st.selectbox('Interaction',interactions,index=interactions.index(row["interaction"]) if row else 0,key=f'{key}-{i}-type')
                atoms=st.text_input('Ligand Atoms',value=row.get("ligand_atoms", ""),key=f'{key}-{i}-atoms',placeholder='e.g. SAM:N3, SAM:O4')
                values.append({'interaction':interaction,'ligand_atoms':atoms})
            else:
                alphabet = list("ACDEFGHIKLMNPQRSTVWY")
                aa=st.selectbox('Amino Acid',alphabet,index=alphabet.index(row["amino_acid"]) if row else 0,key=f'{key}-{i}-aa')
                probability=st.number_input('Probability',0.,1.,float(row.get("probability", .1)),key=f'{key}-{i}-probability')
                values.append({'amino_acid':aa,'probability':probability})
            st.button('Delete Object',key=f'{key}-{i}-delete',on_click=_remove_object,args=(key,i))
    st.button("Add New Object", key=key+"-add",
              on_click=lambda: st.session_state.update({count_key: st.session_state[count_key] + 1}))
    return values


def _source(owner_id, key="rfd4-target", label="Input Structure", multiple=False, project_id="", initial_paths=()):
    extension = _pills("File format", ["PDB", "CIF"], "PDB", key=key + "-format")
    formats = ("pdb", "ent") if extension == "PDB" else ("cif", "mmcif")
    if multiple:
        choices = select_dataset_files(label, formats=formats, multiple=True, key=key + "-datasets",
                                       project_id=project_id, initial_paths=initial_paths)
        paths = [str(path) for path in inputs.store_structure_uploads(choices, owner_id)]
    else:
        source = render_saved_protein_source(owner_id=owner_id, project_id=project_id or "", key_prefix=key, formats=formats)
        if source.path:
            paths = [str(source.path)]
        else:
            chosen = select_dataset_files("Saved complex, motif or other structure", formats=formats,
                                          key=key + "-complex", project_id=project_id)
            fetched = st.session_state.get(key + "-fetched-target")
            paths = [str(chosen.path)] if chosen else [fetched] if fetched and Path(fetched).is_file() else []
    if not multiple and paths:
        a,b=st.columns([1,1])
        trim=a.checkbox('Trim '+extension.lower(),key=key+'-trim')
        if b.toggle('View',key=key+'-view'):
            molstar_custom_component([StructureVisualization(pdb=Path(paths[0]).read_text(),color='molecule-type',representation_type='cartoon')],key=key+'-viewer',height=340)
        if trim: paths=[_trim_source(Path(paths[0]),owner_id,key)]
    return paths


def _trim_source(path,owner_id,key):
    import gemmi,hashlib
    from mn_molecular_design_studio.design_validation import read_structure,protein_chains
    from Bio.PDB import MMCIFIO,Select
    chains=protein_chains(read_structure(path)); ranges={}
    for chain,residues in chains.items():
        a,b=st.columns(2)
        low=a.number_input(f'Chain {chain} start',value=int(residues[0].id[1]),key=key+'-trim-'+chain+'-low')
        high=b.number_input(f'Chain {chain} end',value=int(residues[-1].id[1]),key=key+'-trim-'+chain+'-high')
        if low>high: raise ValueError('Trim start must precede trim end.')
        ranges[chain]=(low,high)
    if path.suffix.lower() in {'.pdb','.ent'}:
        class Retained(Select):
            def accept_residue(self,residue):
                bounds=ranges.get(residue.parent.id)
                return residue.id[0]!=' ' or bounds is None or bounds[0]<=residue.id[1]<=bounds[1]
        import io
        output=io.StringIO(); writer=MMCIFIO();writer.set_structure(read_structure(path));writer.save(output,Retained());data=output.getvalue().encode()
    else:
        document=gemmi.cif.read_file(str(path));block=document.sole_block();atoms=block.get_mmcif_category('_atom_site.')
        keep=[]
        for i,chain in enumerate(atoms['auth_asym_id']):
            number=atoms['auth_seq_id'][i]; bounds=ranges.get(chain)
            keep.append(bounds is None or not str(number).lstrip('-').isdigit() or bounds[0]<=int(number)<=bounds[1])
        block.set_mmcif_category('_atom_site.',{name:[v for v,k in zip(values,keep) if k] for name,values in atoms.items()})
        # Full sequence records would make parsers restore trimmed residues as
        # unresolved positions. Keep chemistry tables and polymer types intact.
        for category in ('_entity_poly_seq.','_pdbx_poly_seq_scheme.'):
            block.set_mmcif_category(category,{})
        polymer=block.get_mmcif_category('_entity_poly.')
        for name in ('pdbx_seq_one_letter_code','pdbx_seq_one_letter_code_can'):polymer.pop(name,None)
        if polymer:block.set_mmcif_category('_entity_poly.',polymer)
        data=document.as_string().encode()
    destination=user_input_root(owner_id)/'rfd4-proteina'/hashlib.sha256(data).hexdigest()[:16]/'trimmed.cif'
    destination.parent.mkdir(parents=True,exist_ok=True);destination.write_bytes(data)
    return str(destination)


def _chain_choices(path):
    if not path:return []
    from mn_molecular_design_studio.design_validation import read_structure,protein_chains
    return list(protein_chains(read_structure(Path(path))))


def _residues(title, path, chains, key, *, initial="", rerun_scope=None, viewer_heading=False):
    st.markdown(f'**{title}**')
    if not path or not chains:
        st.caption('Please upload a structure and select chains to enable residue selection')
        return ''
    from mn_molecular_design_studio.target_editor import TargetDesignInput,_render_residue_viewer,_increment_session_counter,_rerun
    from mn_molecular_design_studio.design_validation import read_structure,protein_chains
    rows=protein_chains(read_structure(Path(path))); valid={(c,r.id[1]) for c in chains for r in rows.get(c,[])}
    st.session_state[key] = st.session_state.get(key, initial)
    revision=key+'-revision';st.session_state.setdefault(revision,0)
    pending=key+'-pending-viewer-selection'
    if pending in st.session_state: st.session_state[key]=st.session_state.pop(pending)
    a,b,c=st.columns([5,1,1],vertical_alignment='bottom')
    if b.button('Select all',key=key+'-all'):
        st.session_state[key]=','.join(f'{chain}:{number}' if not chain.isalpha() else f'{chain}{number}' for chain,number in sorted(valid));_increment_session_counter(revision);_rerun(rerun_scope)
    if c.button('Clear',key=key+'-clear',disabled=not st.session_state[key]): st.session_state[key]='';_increment_session_counter(revision);_rerun(rerun_scope)
    value=a.text_input('Chosen Residues',key=key,placeholder='e.g. A25, A30-35',on_change=_increment_session_counter,args=(revision,))
    target=TargetDesignInput(label=title,key_prefix=key,source_path=Path(path),design_path=Path(path),chains=chains,
                            source_text=Path(path).read_text(),design_text=Path(path).read_text(),hotspot_state_key=key,valid_residues=valid)
    if viewer_heading:
        st.markdown("#### MolView")
    _render_residue_viewer(target,kind='hotspots',height=280,show_structure_tools=False,rerun_scope=rerun_scope)
    return value


def _optional(task, o, p, path, chains, folding, *, condition_spec=False, cuda=False, key="rfd4",
              rerun_scope=None, generation_only=False):
    from mn_molecular_design_studio.rfd4_settings_ui import (
        render_design_run_options, render_folding_sampling, render_sampling_steps, render_seed,
    )

    if task != 'score_structures':
        p['nsteps'] = render_sampling_steps(p.get("nsteps", 60), key=f"{key}-steps-{task}")
        p['seed'] = render_seed(p.get("seed"), key=f"{key}-seed-{task}")
    if folding:
        o.update(render_folding_sampling(o, key=key, cuda=cuda, suffix='-'+task))
        return
    if task != 'score_structures':
        settings, _ = render_design_run_options(o, key=key, cuda=cuda, suffix='-'+task)
        o.update(settings)
    with st.popover("Native model overrides"):
        _native_design_options(task, o, p, path, chains, condition_spec=condition_spec, cuda=cuda,
                               key=key, rerun_scope=rerun_scope, generation_only=generation_only)


def _native_design_options(task, options, params, path, chains, *, condition_spec, cuda, key, rerun_scope,
                           generation_only):
    from mn_molecular_design_studio.rfd4_settings_ui import render_folding_recycles, render_sampler_overrides

    def choice(name, title, choices, default, widget, labels=None):
        options[name] = _pills(title, choices, options.get(name, default), key=f"{key}-{widget}", labels=labels)

    def toggle(name, title, widget, default=False):
        options[name] = st.checkbox(title, value=options.get(name, default), key=f"{key}-{widget}")

    def text(name, title, widget, placeholder=None):
        options[name] = st.text_input(title, value=options.get(name, ""), key=f"{key}-{widget}", placeholder=placeholder)

    antibody = task in ("nanobody", "antibody", "tcr")
    design_type = options.get("score_design_type", task)
    if task == "score_structures":
        toggle("refold", "Check Designs by Refolding", "score-refold", True)
    else:
        if task in ("protein_binder", "small_molecule_binder", "dna_binder", "unconditional"):
            text("cath", "Fold Class (CATH)", f"cath-{task}", "e.g. 2.60.40")
        if antibody:
            options["cdr_lengths"] = _objects("CDR Lengths", f"{key}-cdr-lengths-{task}",
                                               initial=options.get("cdr_lengths") or ())
        if task in ("protein_binder", "nanobody", "antibody", "tcr") and not condition_spec:
            choice("hotspot_atoms", "Hotspot Atoms", ["whole", "sidechain", "tip", "single"], "whole", f"hotspot-atoms-{task}",
                   {"whole": "Whole residue", "sidechain": "Side chain", "tip": "Side-chain tip", "single": "Single atom"})
            st.caption({
                "whole": "Mark all resolved atoms in each chosen residue.",
                "sidechain": "Mark side-chain atoms; use CA for glycine.",
                "tip": "Mark atoms beyond CB; use CB for alanine and CA for glycine.",
                "single": "Mark the resolved side-chain atom farthest from CA.",
            }[options["hotspot_atoms"]])
        if task in ("protein_binder", "nanobody", "antibody", "tcr", "small_molecule_binder", "dna_binder") and not condition_spec:
            toggle("repack_target", "Repack Target Side Chains", f"repack-{task}", True)
        if antibody:
            choice("framework_atoms", "Framework Atoms To Hold", ["backbone", "all"], "backbone", f"framework-atoms-{task}",
                   {"backbone": "Backbone only", "all": "All atoms"})
            if task in ("antibody", "tcr"):
                toggle("dock_independently", "Dock Chains Independently", f"dock-{task}")
            if task != "nanobody" or options.get("nanobody_framework") == "Your own nanobody":
                toggle("keep_constant_domains", "Keep Constant Domains", f"constant-{task}")
        if task in ("motif_scaffolding", "enzyme"):
            options["scaffold_lengths"] = _objects("Scaffold Lengths", f"{key}-scaffold-lengths-{task}",
                                                    initial=options.get("scaffold_lengths") or ())
            if task == "enzyme":
                explicit = options.get("scaffold_total_explicit")
                low = st.number_input("Minimum Scaffold Length", 20, 1024,
                                      value=params.get("length_min") if explicit else None, key=f"{key}-scaffold-min")
                high = st.number_input("Maximum Scaffold Length", 20, 1024,
                                       value=params.get("length_max") if explicit else None, key=f"{key}-scaffold-max")
                options["scaffold_total_explicit"] = low is not None or high is not None
                params["length_min"] = low if low is not None else high or 180
                params["length_max"] = high if high is not None else params["length_min"]
                text("active_site_atoms", "Active Site Atoms By Residue", "active-site-atoms", "A102:CG,OD2 A195:NE2")
        if task in ("enzyme", "small_molecule_binder"):
            text("ligands_to_keep", "Ligands To Keep", f"ligands-{task}", "SAM, ATP, MG")
            text("ligand_atoms_to_hold", "Ligand Atoms To Hold", f"ligandhold-{task}", "SAM:O2, SAM:C5")
            if task == "enzyme":
                text("ligand_hbond_donors", "Ligand H-Bond Donors", "ligand-hbond-donors", "SAM:N3")
                text("ligand_hbond_acceptors", "Ligand H-Bond Acceptors", "ligand-hbond-acceptors", "SAM:O2")
            else:
                choice("ligand_burial", "Ligand Burial", ["model", "buried", "intermediate", "exposed"], "model", "burial",
                       {"model": "Model decides", "buried": "Buried", "intermediate": "Partly buried", "exposed": "Exposed"})
                text("exposed_ligand_atoms", "Exposed Ligand Atoms", "exposed-ligand-atoms", "SAM:N6")
                options["ligand_interactions"] = _objects("Ligand Interactions", f"{key}-ligand-interactions", "interaction",
                                                          initial=options.get("ligand_interactions") or ())
        if task == "existing_structure":
            operation = options.get("operation")
            if operation == "diversify":
                choice("noise_mode", "Noise Mode", ["fraction", "levels"], "fraction", "noise-mode",
                       {"fraction": "Fraction", "levels": "Levels"})
                if options["noise_mode"] == "levels":
                    for name, title in (("backbone_level", "Backbone Level"), ("sequence_level", "Sequence Level")):
                        options[name] = st.number_input(title, .01, .99, value=options.get(name, .8), key=f"{key}-{name}")
                options["redesign_shell"] = st.number_input("Redesign Shell (Angstroms)", 1., 30.,
                                                            value=options.get("redesign_shell"), key=f"{key}-redesign-shell")
            if operation in ("diversify", "inverse_folding"):
                toggle("hold_kept_in_place", "Hold Kept Residues In Place", "hold-kept", True)
            if operation == "diversify":
                for name, title in (("helix_residues", "Helix Residues"), ("strand_residues", "Strand Residues"), ("loop_residues", "Loop Residues")):
                    options[name] = _residues(title, path, chains, f"{key}-{name}",
                                              initial=options.get(name, ""), rerun_scope=rerun_scope)
        if task != "rna_design" and not cuda:
            rewards = ["Off", "Interface contacts", "Low clashes"]
            if not generation_only:
                rewards.append("Best by refolding")
            choice("reward_search", "Reward Search", rewards, "Off", f"reward-{task}")
        options.update(render_sampler_overrides(options, key=key, suffix=f"-{task}"))
        if task not in ("rna_design", "custom_conditions"):
            options["exclude_amino_acids"] = st.multiselect("Exclude Amino Acids", list("ACDEFGHIKLMNPQRSTVWY"),
                default=options.get("exclude_amino_acids") or [], key=f"{key}-exclude-{task}")
        if task in ("protein_binder", "small_molecule_binder", "dna_binder", "unconditional"):
            preferences = _objects("Favor Amino Acids", f"{key}-favor-{task}", "favor",
                                   initial=options.get("favor_amino_acids") or {})
            options["favor_amino_acids"] = {row["amino_acid"]: row["probability"] for row in preferences}
        if not cuda:
            toggle("cluster", "Cluster Designs", f"cluster-{task}")
        toggle("filter_conditions", "Drop Designs That Break Conditions", f"filter-{task}", True)
        if not cuda and not generation_only and task not in ("antibody", "tcr", "rna_design", inputs.CYCLIC_TASK):
            toggle("refold", "Check Designs by Refolding", f"refold-{task}", True)
        else:
            options["refold"] = False
    if options.get("refold"):
        fields = []
        if design_type in ("protein_binder", "nanobody", "antibody", "tcr", "small_molecule_binder", "dna_binder", "enzyme"):
            fields.append(("interface_error_limit", "Interface Error Limit"))
        if design_type in ("protein_binder", "nanobody", "antibody", "tcr", "dna_binder"):
            fields.append(("binder_rmsd_limit", "Binder RMSD Limit"))
        if design_type in ("unconditional", "small_molecule_binder", "enzyme", "motif_scaffolding"):
            fields.append(("refold_backbone_rmsd_limit", "Refold Backbone RMSD Limit"))
        if design_type in ("enzyme", "motif_scaffolding"):
            fields.append(("motif_rmsd_limit", "Motif RMSD Limit"))
        for name, title in fields:
            options[name] = st.number_input(title, .1, 30., value=options.get(name),
                                            placeholder="Authors' limit", key=f"{key}-{name}-{task}")
    if not cuda and not generation_only and task in ("protein_binder", "small_molecule_binder", "dna_binder"):
        toggle("apo", "Check Binders Fold Alone", f"apo-{task}")
    if not cuda and task in ("protein_binder", "small_molecule_binder"):
        toggle("energy", "Score Interface Energy", f"energy-{task}")
    if not cuda and task not in ("antibody", "tcr", "rna_design", "score_structures"):
        toggle("developability", "Score Developability", f"developability-{task}")
    if options.get("refold") or options.get("apo") or options.get("reward_search") == "Best by refolding":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_oracle import compatible_engines

        engines = compatible_engines(design_type)
        choices = list(engines)
        initial = options.get("folding_engine")
        initial = initial if initial in engines else choices[0]
        options["folding_engine"] = st.selectbox("Folding Engine", choices, index=choices.index(initial),
                                                 format_func=engines.get, key=f"{key}-engine-{task}")
        options["folding_recycles"] = render_folding_recycles(
            options.get("folding_recycles") or 5, key=f"{key}-recycles-{task}",
        )
        if options["folding_engine"] == "alphafold3":
            toggle("accept_alphafold3_terms", "Accept official AlphaFold3 weight terms", f"af3-terms-{task}")


def _structure_task_settings(task, options, params, path, chains, *, key="rfd4", sequence_input=False,
                             initial_chains=None, initial_hotspots="", rerun_scope=None, connected=False):
    ready = True
    if task == "nanobody":
        options["nanobody_framework"] = _pills(
            "Nanobody Framework", inputs.FRAMEWORKS, options.get("nanobody_framework", "Vobarilizumab"), key=f"{key}-framework",
        )
        st.caption("Upload one structure containing your nanobody and its target."
                   if options["nanobody_framework"] == "Your own nanobody"
                   else "A built-in framework. Provide the target alone.")
    if task == "score_structures":
        labels = {
            "unconditional": "Single Protein", "protein_binder": "Protein Binder", "nanobody": "Nanobody",
            "antibody": "Antibody", "tcr": "TCR", "motif_scaffolding": "Motif Scaffold", "enzyme": "Enzyme",
            "small_molecule_binder": "Small Molecule Binder", "dna_binder": "DNA Binder",
        }
        options["score_design_type"] = _pills(
            "Design Type", list(labels), options.get("score_design_type", "protein_binder"), key=f"{key}-score-type", labels=labels,
        )
        designed = options.get("designed_chain")
        options["designed_chain"] = st.selectbox("Designed Chain", chains,
            index=chains.index(designed) if designed in chains else None, placeholder="Select a chain", key=f"{key}-score-chain") or ""
        ready = bool(options["designed_chain"])
    if task in ("protein_binder", "nanobody", "antibody", "tcr", "small_molecule_binder", "dna_binder"):
        selected = chains[:1] if task in ("protein_binder", "nanobody", "antibody", "tcr") else []
        if initial_chains is not None:
            selected = [chain for chain in initial_chains if chain in chains]
        params["target_chains"] = st.multiselect("Target Chains", chains, default=selected, key=f"{key}-target-chains-{task}")
    if task in ("antibody", "tcr") or (task == "nanobody" and options["nanobody_framework"] == "Your own nanobody"):
        options["design_chains"] = st.multiselect("Design Chains", chains,
            default=[chain for chain in options.get("design_chains", []) if chain in chains], key=f"{key}-design-chains-{task}")
        options["cdr_residues"] = _residues("CDR Residues", path, options["design_chains"], f"{key}-cdr-{task}",
                                           initial=options.get("cdr_residues", ""), rerun_scope=rerun_scope)
        ready = ready and bool(options["design_chains"]) and bool(options["cdr_residues"])
        if set(options["design_chains"]) & set(params["target_chains"]):
            st.error("Target and design chains must be separate.")
            ready = False
    if task in ("protein_binder", "small_molecule_binder", "dna_binder", "unconditional"):
        low, high = {"small_molecule_binder": (100, 155), "dna_binder": (120, 150), "unconditional": (100, 100)}.get(task, (60, 120))
        params["length_min"], params["length_max"] = render_length_limits(
            params.get("length_min", low), params.get("length_max", high),
            keys=(f"{key}-min-{task}", f"{key}-max-{task}"), binder=task != "unconditional",
        )
        ready = ready and params["length_min"] <= params["length_max"]
    if task in ("protein_binder", "nanobody", "antibody", "tcr"):
        params["hotspots"] = _residues("Hotspot Residues", path, params["target_chains"], f"{key}-hotspots-{task}",
                                      initial=initial_hotspots, rerun_scope=rerun_scope, viewer_heading=connected)
    if task in ("motif_scaffolding", "enzyme"):
        options["motif_residues"] = _residues("Motif Residues", path, chains, f"{key}-motif-{task}",
                                            initial=options.get("motif_residues", ""), rerun_scope=rerun_scope)
        labels = {"all": "All atoms", "backbone": "Backbone only", "sidechain_beyond_cb": "Side chain beyond CB", "tip": "Functional tips"}
        order = ["sidechain_beyond_cb", "tip", "all", "backbone"] if task == "enzyme" else ["all", "backbone", "sidechain_beyond_cb"]
        if task == "enzyme":
            labels["all"] = "All resolved atoms"
        default_atoms = "tip" if task == "enzyme" else "all"
        chosen_atoms = options.get("motif_atoms", default_atoms)
        options["motif_atoms"] = _pills("Active Site Atoms To Hold" if task == "enzyme" else "Motif Atoms To Hold",
            order, chosen_atoms if chosen_atoms in order else default_atoms, key=f"{key}-motif-atoms-{task}", labels=labels)
        options["unindex_motif"] = st.checkbox("Let The Model Place The Motif",
            value=options.get("unindex_motif", task == "enzyme"), key=f"{key}-motif-place-{task}")
        ready = ready and bool(options["motif_residues"])
    if task in ("enzyme", "small_molecule_binder"):
        options["ligand_pose"] = _pills("Ligand Pose", ["generated", "fixed"], options.get("ligand_pose", "generated"),
            key=f"{key}-ligand-pose-{task}", labels={"generated": "Generated", "fixed": "Held as uploaded"})
    if task == "dna_binder":
        options["dna_conditioning"] = _pills("DNA Conditioning", ["sequence", "structure"], options.get("dna_conditioning", "sequence"),
            key=f"{key}-dna-conditioning", labels={"sequence": "Sequence", "structure": "Structure"})
    if task == "existing_structure" and not sequence_input:
        operation = options["operation"]
        if operation != "structure_prediction":
            options["fixed_chains"] = st.multiselect("Chains To Keep Fixed" if operation == "diversify" else "Target Chains",
                chains, default=[chain for chain in options.get("fixed_chains", []) if chain in chains], key=f"{key}-fixed-chains")
        if operation == "sidechain_packing":
            options["ligand_pose"] = _pills("Ligand Pose", ["generated", "fixed"], options.get("ligand_pose", "generated"),
                key=f"{key}-ligand-pose-{task}", labels={"generated": "Generated", "fixed": "Held as uploaded"})
        if operation == "diversify" and st.session_state.get(f"{key}-noise-mode", options.get("noise_mode", "fraction")) == "fraction":
            options["noise_fraction"] = st.number_input("Noise Fraction", .05, 1., value=options.get("noise_fraction", .3),
                                                        key=f"{key}-noise-fraction")
        if operation in ("diversify", "inverse_folding"):
            options["keep_residues"] = _residues("Residues To Keep", path, chains, f"{key}-keep",
                                                initial=options.get("keep_residues", ""), rerun_scope=rerun_scope)
    return ready


def _compute_settings(params, *, key="rfd4", folding=False, cuda=False, standalone=False):
    from mn_molecular_design_studio.rfd4_settings_ui import render_compile_model, render_gpu_batch_size

    with st.popover("Compute settings"):
        if not cuda:
            params["batch_size"] = render_gpu_batch_size(
                params.get("batch_size", inputs.MODEL_COMPUTE_DEFAULTS["batch_size"]),
                key=f"{key}-batch-size", folding=folding,
            )
        params["cpu_cores"] = st.number_input("CPU Cores", 1, 256, params.get("cpu_cores", inputs.DESIGN_CPU_DEFAULT),
                                             key=f"{key}-cpu-cores")
        if not cuda:
            params["compile_model"] = render_compile_model(
                params.get("compile_model", inputs.MODEL_COMPUTE_DEFAULTS["compile_model"]), key=f"{key}-compile-model",
            )
        if standalone:
            return st.checkbox("Prioritize in Scheduler Queue", key=f"{key}-prioritize")
    return False


def _cuda_refold_settings(options, *, generation_only, key):
    from mn_molecular_design_studio.rfd4_settings_ui import DEFAULT_FOLDING_RECYCLES, render_folding_recycles

    options["refold"] = not generation_only
    if not generation_only:
        options["folding_recycles"] = render_folding_recycles(
            options.get("folding_recycles") or DEFAULT_FOLDING_RECYCLES, key=key + "-cuda-recycles", cuda=True,
        )


def render_connected_design(params, target, selections, *, kind, key, owner_id, project_id, allowed_tasks):
    """Render the native design controls using the structure wired to the step."""
    import json
    import re

    from mn_molecular_design_studio.dataset_structure_input import readable_input_path
    from mn_molecular_design_studio.rfd4_settings_ui import render_sample_count
    from mn_molecular_design_studio.target_editor import _hash, render_input_structure

    cuda = kind in {"rfd4_cuda", "rfd4_engine_cuda"}
    generation_only = kind in {"rfd4_engine", "rfd4_engine_cuda"}
    labels = {name: inputs.TASKS[name] for name in allowed_tasks}
    task = render_design_task(params["task"], labels, key=key + "-task")
    same_task = task == params["task"]
    values = {**params, "task": task, "target_structure": "", "target_chains": [], "hotspots": ""}
    selections = selections or {}
    try:
        options = inputs.parse_task_options(params["options_json"]) if same_task else {}
        if same_task and task != "rna_design":
            inputs.validate_options({"task": task, "num_designs": params["num_designs"], "options": options})
        if generation_only and not cuda:
            options["refold"] = False
        if kind == "rfd4":
            options.setdefault("refold", False)
    except ValueError as exc:
        st.error(f"Check the saved RFD4 options. {exc}")
        return params, selections, False
    if not same_task:
        values.pop("length_min")
        values.pop("length_max")
        values.update(input_mode="condition_spec" if task == "custom_conditions" else "guided",
                      condition_spec="", input_files="")
    st.caption(inputs.TASK_HELP[task])
    needs_structure = task not in {"unconditional", "rna_design"}
    path = readable_input_path(target.get("target_pdb")) if needs_structure else None
    try:
        chains = _chain_choices(path)
    except (OSError, ValueError) as exc:
        st.error(f"Could not read the connected structure. {exc}")
        return params, selections, False
    ready = bool(path) or not needs_structure
    if task == "existing_structure":
        options["operation"] = _pills("Operation", list(inputs.OPERATIONS), options.get("operation", "diversify"),
                                     key=key + "-operation", labels=inputs.OPERATIONS)
    if not ready:
        st.info("Load a structure in the connected Target Structure step.")
    if task == inputs.CYCLIC_TASK:
        values["input_mode"] = "annotated_cif"
        values["input_files"] = values["condition_spec"] = ""
        if path:
            try:
                ring, receptors = inputs.cyclic_complex_chains(path)
                values["target_chains"] = receptors
                st.caption(f"Receptor chains {', '.join(receptors)} · cyclic chain {ring}")
            except (OSError, ValueError) as exc:
                st.error(str(exc))
                ready = False
    elif task == "custom_conditions" or values["input_mode"] != "guided":
        modes = ("condition_spec", "annotated_cif") if task == "custom_conditions" else ("guided", "annotated_cif", "condition_spec")
        values["input_mode"] = render_input_method(values["input_mode"], modes, key=f"{key}-mode-{task}")
        if values["input_mode"] == "condition_spec":
            values["condition_spec"] = render_condition_spec(
                values["condition_spec"] or EXAMPLE_SPEC, key=key + "-condition-spec",
            )
    if task == "rna_design":
        options["rna_secondary_structure"] = st.text_area("Secondary Structure (Dot-Bracket)",
            value=options.get("rna_secondary_structure", ""), placeholder="(((....)))", key=key + "-rna-structure")
        ready = bool(options["rna_secondary_structure"].strip()) and ready
    saved_chains = selections.get("target_chains") or target.get("target_chains", "")
    if isinstance(saved_chains, str):
        saved_chains = re.findall(r"[^,;\s]+", saved_chains)
    hotspots = selections.get("hotspots", target.get("hotspots", ""))
    structure_key = f"{key}-{_hash(str(path))}"
    ready = _structure_task_settings(
        task, options, values, path, chains, key=structure_key, initial_chains=saved_chains or None,
        initial_hotspots=hotspots, rerun_scope="fragment", connected=True,
    ) and ready
    residue_tasks = {"protein_binder", "nanobody", "antibody", "tcr", "motif_scaffolding", "enzyme"}
    if path and (task not in residue_tasks or (task in {"protein_binder", "nanobody", "antibody", "tcr"}
                                              and not values["target_chains"])):
        render_input_structure(path.read_text(errors="replace"), key=structure_key + "-preview", height=340)
    if task in ("protein_binder", "nanobody", "antibody", "tcr", "dna_binder"):
        ready = bool(values["target_chains"]) and ready
    values["num_designs"] = 1 if task == "score_structures" else render_sample_count(
        values["num_designs"], key=key + "-count", folding=False, maximum=inputs.DESIGN_COUNT_MAX,
    )
    if task == "protein_binder" and not cuda:
        for field, title in (("avoid_structures", "Structures to Avoid"), ("also_bind_structures", "Structures to Also Bind")):
            if any(readable_input_path(value) is None for value in values[field]):
                st.caption(f"One or more saved entries under {title} are unavailable on this workstation.")
                continue
            try:
                values[field] = _source(owner_id, key=f"{key}-{field}", label=title, multiple=True,
                                        project_id=project_id, initial_paths=values[field])
            except (OSError, ValueError) as exc:
                st.error(str(exc))
                ready = False
        if len(values["avoid_structures"]) + len(values["also_bind_structures"]) > 6:
            st.error("Use at most six structures across both specificity lists.")
            ready = False
    elif not cuda:
        values.update(avoid_structures=[], also_bind_structures=[])
    with st.expander("Advanced settings"):
        _optional(task, options, values, path, chains, False, condition_spec=values["input_mode"] == "condition_spec",
                  cuda=cuda, key=key, rerun_scope="fragment", generation_only=generation_only)
    if cuda:
        _cuda_refold_settings(options, generation_only=generation_only, key=key)
    _compute_settings(values, key=key, cuda=cuda)
    try:
        inputs.validate_options({**values, "options": options})
        if cuda:
            inputs.validate_cuda_option_support(options, refold=not generation_only)
    except ValueError as exc:
        st.error(str(exc))
        ready = False
    values["options_json"] = json.dumps(options)
    if not same_task:
        values.setdefault("length_min", 60)
        values.setdefault("length_max", 120)
    local = {"hotspots": values.pop("hotspots"), "coldspots": ""}
    if selected := values.pop("target_chains"):
        local["target_chains"] = ",".join(selected)
    return values, local, ready


def render_connected_folding(params, *, key, cuda):
    """Render the folding tile's settings for an input supplied by the graph."""
    from mn_molecular_design_studio.rfd4_settings_ui import render_sample_count

    values = {**params, "target_structure": "", "protein_sequences": ""}
    sampling = dict(values["sampling_options"])
    values["num_designs"] = render_sample_count(
        values["num_designs"], key=key + "-count", folding=True, maximum=inputs.DESIGN_COUNT_MAX,
    )
    with st.expander("Advanced settings"):
        _optional("existing_structure", sampling, values, None, [], True, cuda=cuda, key=key)
    _compute_settings(values, key=key, folding=True, cuda=cuda)
    values["sampling_options"] = inputs.folding_sampling_overrides(sampling, cuda=cuda)
    return values


def _render_content(schema:dict,*,owner_id,project_selector,submit,folding=False,cuda=False,generation_only=False):
    if st.button('← Back to All tools',key='rfd4-back'):
        st.session_state['page']='All tools';st.session_state.pop('selected_workflow',None);st.rerun()
    title='RFD4-Proteina Structure Prediction' if folding else 'RFD4-Proteina'
    if cuda:
        title=inputs.CUDA_FOLDING_LABEL if folding else inputs.GENERATION_ONLY_LABEL if generation_only else inputs.CUDA_LABEL
    render_tool_header(
        title, "Predict protein structures with RFD4 while keeping the input sequences fixed." if folding else
        "Generates protein structure and sequence together, from scratch or around a target, motif or ligand.",
        metadata=("Structure prediction" if folding else "Protein design") + (" · CUDA" if cuda else " · v0.0.3"),
        links=(("Source code", "https://github.com/RosettaCommons/RFD4-Proteina"), ("Paper", "https://rfd4-proteina.org/")),
    )
    for col,label,text in zip(st.columns([1,1,1,.8]),['Show Outputs','Show Settings','API Docs','Details'],[
        'CIF structures, sequences and per-design metrics.','The task selects its matching controls.','[RFD4 API and documentation](https://rfd4-proteina.org/latest/)',
        'RFD4 native generation and sequence-conditioned folding. Select a separate folding engine for independent checks.']):
        with col:
            with st.popover(label):st.markdown(text)
    st.divider()
    if notice:=st.session_state.pop('rfd4-example-loaded-notice',None):st.success(notice)
    a,b=st.columns([1.1,1])
    job_name=a.text_input('Job Name',value='rfd4-structure-prediction' if folding else 'rfd4-proteina-design',key='rfd4-job-name')
    with b:project_id=project_selector('rfd4-fold' if folding else 'rfd4-proteina')
    task_labels={**inputs.TASKS,**{key:value['label'] for key,value in PREVIEW_TASKS.items()}}
    if cuda:
        task_labels = {key: label for key, label in task_labels.items() if key not in inputs.CUDA_TASKS_EXCLUDED}
    task_key = 'rfd4-cuda-task-pills' if cuda else 'rfd4-task-pills'
    task='existing_structure' if folding else render_design_task('protein_binder', task_labels, key=task_key)
    preview_task=task in PREVIEW_TASKS
    if not folding:
        st.markdown(PREVIEW_TASKS[task]['description'] if preview_task else inputs.TASK_HELP[task])
    p={'task':'protein_binder' if task=='idr_peptide_binder' else task,'input_mode':'guided','job_name':job_name,'target_chains':[],'input_files':[],'hotspots':''};o={};p['options']=o
    ready=True;path=None;chains=[]
    if task=='existing_structure':
        o['operation']='structure_prediction' if folding else _pills('Operation',list(inputs.OPERATIONS),'diversify',key='rfd4-operation',labels=inputs.OPERATIONS)
    if task=='custom_conditions':
        p['input_mode']=render_input_method(
            'condition_spec', ('condition_spec','annotated_cif'), key='rfd4-custom-mode', label='Conditions Input',
        )
    sequence_input=folding and st.radio('Input',['Protein sequence','Structure'],horizontal=True)=='Protein sequence'
    if task=='idr_peptide_binder':
        p['input_mode']='condition_spec'
        fasta_text=st.text_area('Target FASTA (IDR region)',placeholder='>target_idr\nPaste one IDR sequence',key='rfd4-idr-preview-fasta')
        hotspot_text=st.text_input('Optional hotspot residues',placeholder='e.g. A5, A8-12',key='rfd4-idr-preview-hotspots')
        p['length_min']=st.number_input('Minimum Binder Length',20,1024,70,key='rfd4-idr-min-length')
        p['length_max']=st.number_input('Maximum Binder Length',20,1024,110,key='rfd4-idr-max-length')
        p['target_chains']=['A']
        p['hotspots']=hotspot_text
        ready=False
        if fasta_text.strip():
            try:
                target_sequence=inputs.parse_idr_fasta(fasta_text)
                target_path=inputs.store_idr_sequence_carrier(target_sequence,user_input_root(owner_id))
                p['target_structure']=str(target_path)
                p['input_files']=[str(target_path)]
                p['condition_spec']=inputs.idr_binder_condition_spec(
                    target_sequence,target_filename=target_path.name,
                    binder_length_min=p['length_min'],binder_length_max=p['length_max'],hotspots=hotspot_text,
                )
                ready=p['length_min']<=p['length_max']
                with st.expander('RFD4 condition specification'):
                    st.code(p['condition_spec'],language='yaml')
            except ValueError as exc:
                st.error(str(exc))
        st.info('Experimental sequence-only target mode: the CIF contains an ideal extended backbone only to carry residue identity. C_SEQ fixes the target sequence; no C_CRD or C_CRDGRP condition is added, so target coordinates are free. Hotspots add C_HOT contact guidance without fixing coordinates. This does not predict or validate the IDR ensemble.')
        st.caption('Hotspot positions are 1-based positions in the pasted FASTA sequence. The native RFD4 protein-binder workflow and its configured Results are used.')
    elif task == inputs.CYCLIC_TASK:
        st.caption("Supply the receptor, ring bond and design conditions in one annotated mmCIF.")
        upload = select_dataset_files('Annotated cyclic complex', formats=['cif', 'mmcif'], key='rfd4-cyclic-complex')
        ready = False
        if upload:
            try:
                path, = inputs.store_structure_uploads([upload], owner_id)
                ring, receptors = inputs.cyclic_complex_chains(path)
                p["target_chains"] = receptors
                p["target_structure"] = str(path)
                p["input_mode"] = "annotated_cif"
                ready = True
                st.caption(f"Receptor chains {', '.join(receptors)} · cyclic chain {ring}")
            except (ValueError, OSError) as exc:
                st.error(str(exc))
        o["refold"] = False
    elif sequence_input:
        p['protein_sequences']=st.text_area('Protein sequence(s)',placeholder='Paste sequence or FASTA; use separate records for chains.')
        ready=bool(p['protein_sequences'].strip())
    elif task=='rna_design':
        o['rna_secondary_structure']=st.text_area('Secondary Structure (Dot-Bracket)',placeholder='(((....)))')
        ready=bool(o['rna_secondary_structure'].strip())
        st.caption('Use paired brackets for stems, . for unpaired positions, and ? for unspecified positions. Lengths above 256 are beyond the reported training range.')
    elif task!='unconditional':
        multiple=task in ('score_structures','custom_conditions')
        files=_source(owner_id,label='Structures to Score' if task=='score_structures' else 'Input Structure',
                      multiple=multiple,project_id=project_id or "")
        ready=bool(files);path=files[0] if files else None;chains=_chain_choices(path)
        if multiple:p['input_files']=files
        else:p['target_structure']=path
        if task=='custom_conditions' and p['input_mode']=='condition_spec':
            upload=st.file_uploader('Condition File',type=['yaml','yml','json'],key='rfd4-custom-yaml')
            p['condition_spec']=render_condition_spec(upload.getvalue().decode() if upload else EXAMPLE_SPEC)
    ready = _structure_task_settings(task, o, p, path, chains, sequence_input=sequence_input) and ready
    from mn_molecular_design_studio.rfd4_settings_ui import render_sample_count

    p['num_designs'] = 1 if task == 'score_structures' else render_sample_count(
        1 if folding else inputs.DESIGN_COUNT_DEFAULT, key='rfd4-count', folding=folding, maximum=inputs.DESIGN_COUNT_MAX,
    )
    if task=='protein_binder' and not cuda:
        p['avoid_structures']=_source(owner_id,key='rfd4-avoid',label='Structures to Avoid',multiple=True)
        p['also_bind_structures']=_source(owner_id,key='rfd4-alsobind',label='Structures to Also Bind',multiple=True)
    if task=='idr_peptide_binder':
        with st.expander('Advanced settings'):_optional('protein_binder',o,p,path,chains,folding,condition_spec=True,cuda=cuda)
    elif not preview_task:
        with st.expander('Advanced settings'):_optional(task,o,p,path,chains,folding,cuda=cuda)
    if cuda and not folding:
        _cuda_refold_settings(o, generation_only=generation_only, key="rfd4")
    if folding:o.update(refold=False,filter_conditions=False)
    prioritize = _compute_settings(p, folding=folding, cuda=cuda, standalone=True)
    campaign_ready = True
    if not folding and not cuda and task in {'protein_binder', 'idr_peptide_binder'}:
        with st.expander('Campaign objective (optional)'):
            from mn_molecular_design_studio.distributed_campaign_config_ui import render_campaign_config_editor
            campaign, campaign_ready = render_campaign_config_editor(
                st, 'rfd4', None, key='rfd4-native-campaign', seed=int(p.get('seed') or 0),
                generation_cpu_cores=p.get('cpu_cores'),
            )
            if campaign:
                p['distributed_campaign'] = campaign
    if not folding and not cuda:
        st.button('Load example inputs',on_click=_load_example_inputs,args=('pd_l1_binder',owner_id),key='rfd4-load-example')
    validate_clicked, submit_column, _ = st.columns([1.25,1,1])
    validate_clicked=validate_clicked.button('Validate / Prepare',disabled=not ready,key='rfd4-validate-prepare')
    clicked=submit_column.button('Submit',type='primary',disabled=not ready or not campaign_ready or not project_id,key='rfd4-submit')
    st.caption('Validate / Prepare checks the inputs in the RFD4 container. It does not create a job or run inference.')
    if validate_clicked:
        try:
            with st.spinner('Checking inputs with RFD4…'):
                from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_proteina_prepare import validate_inputs
                report=validate_inputs(p)
            st.success(f"RFD4 input preparation passed for {report['count']} input(s). No job was created.")
            for item in report['items']:
                st.write(f"**{item['name']}** · {item['atoms']} atoms · designed chains: {', '.join(item['designed_chains']) or 'none'} · target chains: {', '.join(item['target_chains']) or 'none'}")
                for warning in item['warnings']:
                    st.warning(str(warning))
        except (ValueError,OSError,RuntimeError) as exc:
            st.error(str(exc))
    if clicked:
        try:
            inputs.validate_options(p)
            if cuda:
                inputs.validate_cuda_option_support(o, refold=not folding and not generation_only)
            if folding:
                params={k:v for k,v in p.items() if k in {'target_structure','protein_sequences','num_designs','nsteps','seed','options','cpu_cores','job_name','batch_size','compile_model'}}
                workflow = inputs.CUDA_FOLDING_WORKFLOW if cuda else 'refolding.rfd4_proteina'
                submit(schema,workflow,params,project_id,{'prioritize':prioritize},title)
            else:
                workflow = 'design.rfd4_proteina'
                if cuda:
                    workflow = inputs.GENERATION_ONLY_WORKFLOW if generation_only else inputs.CUDA_WORKFLOW
                submit(schema,workflow,p,project_id,{'prioritize':prioritize},title)
        except (ValueError,OSError) as exc:st.error(str(exc))
    if not project_id:st.caption('Select a project to submit.')


def render_folding_setup(schema,**kwargs):render_setup(schema,folding=True,**kwargs)


def render_results(run_id: str, run_dir: Path, candidates: list[dict], parameters: dict, result: dict) -> None:
    folding = ((parameters.get("options") or {}).get("operation") == "structure_prediction"
               or bool(parameters.get("protein_sequences"))
               or any((row.get("metrics") or {}).get("result_kind") == "structure_prediction" for row in candidates))
    st.subheader("RFD4-Proteina structure predictions" if folding else "RFD4-Proteina designs")
    st.caption("RFD4 predicts coordinates with the protein sequences held fixed." if folding else
               "RFDiffusion4-Proteina co-designs sequence and structure. Selected refolding checks and native metrics are recorded with each run. Continue with other prediction or analysis nodes in a pipeline.")
    if not candidates:
        st.info("No retained structures. Check the native metrics and run logs for filtering decisions or errors.")
        return
    import pandas as pd

    rows = []
    for candidate in candidates:
        metrics = candidate.get("metrics") or {}
        rows.append({
            "Design": candidate.get("candidate_id"),
            "Sequence": candidate.get("binder_sequence") or "—",
            "Designed Chains": ", ".join(candidate.get("binder_chains") or []),
            "Designed Residues": len(candidate.get("binder_sequence") or "") or "—",
            "Target Chains": ", ".join(candidate.get("target_chains") or []) or "—",
            "Total Residues": metrics.get("generated_residue_count"),
        })
    st.dataframe(pd.DataFrame(rows), hide_index=True, use_container_width=True)
    selected = st.selectbox("Design to view", range(len(candidates)), format_func=lambda i: candidates[i].get("candidate_id", f"Design {i + 1}"), key=f"rfd4-result-{run_id}")
    candidate = candidates[selected]
    path = Path(candidate.get("complex_pdb") or "")
    if path.is_file():
        try:
            molstar_custom_component(
                [StructureVisualization(pdb=path.read_text(errors="ignore"), color="molecule-type", representation_type="cartoon")],
                key=f"rfd4-view-{run_id}-{selected}", height=560, show_controls=True, show_structure_tools=False,
            )
            st.download_button("Download selected CIF", path.read_bytes(), file_name=path.name, key=f"rfd4-download-{run_id}-{selected}")
        except (OSError, UnicodeDecodeError):
            st.warning("The structure is available in the run artifacts but could not be displayed in the viewer.")

    representation = (candidate.get("raw_metadata") or {}).get("design_representation") or {}
    evidence = representation.get("oracle_pae")
    if evidence and st.toggle("Show internal refold PAE", key=f"rfd4-show-pae-{run_id}-{selected}"):
        from mn_molecular_design_studio.cache_provenance import file_digest
        from mn_molecular_design_studio.cofolding_results import local_artifact
        from mn_molecular_design_studio.cofolding_results_ui import render_openfold3_pae

        model = local_artifact(run_dir, evidence.get("oracle_model_path"))
        pae = local_artifact(run_dir, evidence.get("pae_path"))
        try:
            if (model is None or pae is None or file_digest(model) != evidence.get("oracle_model_sha256")
                    or file_digest(pae) != evidence.get("pae_sha256")):
                st.info("The matching OpenFold3 confidence files are unavailable for this design.")
                return
            render_openfold3_pae(model, pae, key=f"rfd4-pae-{run_id}-{selected}")
        except (OSError, ValueError, RuntimeError):
            st.info("The matching OpenFold3 confidence files could not be read.")
