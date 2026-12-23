"""Show the actual input beside its independently permission-checked library record."""
import streamlit as st

from . import compound_forms as forms


def _comparison(smiles, prepared):
    st.caption(" · ".join(forms.compare(smiles, prepared)))
    if smiles != prepared:
        st.caption("Dataset SMILES")
        st.code(smiles, language=None, wrap_lines=True)
    st.caption("Docking input")
    st.code(prepared, language=None, wrap_lines=True)


def pose_details(database, user, row, prefix):
    form = row.get("compound_form")
    if not form:
        return
    with st.expander("Compound form", key=prefix+"-form", on_change="rerun") as panel:
        if not panel.open:
            return
        source = forms.source_member(database, user, row["owner"], row["project"], form)
        if source:
            st.text(f"{source['dataset']} · {source['name']}")
            _comparison(source["smiles"], form["smiles"])
            if form.get("selection"):
                st.text(form["selection"])
        else:
            st.caption("No unique accessible source entry. Showing the input recorded for this attempt.")
            st.code(form["smiles"], language=None, wrap_lines=True)
        if row.get("registered_smiles") != form["smiles"]:
            st.caption("The result group stores a different SMILES. This pose uses the attempt’s input.")
        st.caption("Attempt " + form["attempt"][:8] + " · Input table " + form["input_sha256"][:12])


def member_details(database, user, group, record):
    origin = group.get("origin") or {}
    if not isinstance(origin, dict) or not origin.get("source_import_run_id"):
        return
    cid = record["metadata"].get("compound_id")
    smiles = [c["smiles"] for c in record["components"] if c.get("smiles")]
    if not cid or len(smiles) != 1:
        return
    with st.expander("Docking inputs for this dataset", key="dataset-forms-"+group["id"],
                     on_change="rerun") as panel:
        if not panel.open:
            return
        rows = forms.dataset_forms(database, user, group["id"])
        if not rows:
            st.caption("No accessible docking records link to this import.")
            return
        count = len({r["compound"] for r in rows})
        st.caption(f"{group['molecule_count']} dataset entries · {count} compound IDs in saved docking inputs")
        choices = sorted({r["smiles"] for r in rows if r["compound"] == cid})
        if not choices:
            st.info("No separate docking input is recorded under this ID. See the original selection notes below.")
        for prepared in choices:
            _comparison(smiles[0], prepared)
        notes = sorted({r["selection"] for r in rows if r["selection"]})
        if notes:
            st.markdown("**Original selection notes**")
            for note in notes:
                st.text(note)
