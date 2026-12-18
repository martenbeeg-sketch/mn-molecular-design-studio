import { ColorListName } from "molstar/lib/mol-util/color/lists";


// analogous to ContigSegment in python
export type ContigSegment = {
    start: number;
    end: number;
    chain: string;
    color: string | null;
    start_label: string | null;
    middle_label: string | null;
    end_label: string | null;
}

export type SequenceSelection = {
    chainId: string;
    residues: number[];
    insertionCode?: string | null;
};

export type StreamlitComponentValue = {
    sequenceSelections: SequenceSelection[];
    rangeEnd?: Omit<NonNullable<StreamlitComponentValue["residuePick"]>, "eventId">;
    residuePick?: {
        eventId: string;
        chainId: string;
        residueNumber: number;
        insertionCode: string;
        residueName: string;
    };
};

export type ChainVisualization = {
    chain_id: string;
    color: "uniform" | "chain-id" | "hydrophobicity" | "plddt" | "molecule-type" | "secondary-structure" | "residue-name" | "residue-charge";
    color_params: ColorParameters | null;
    representation_type: "cartoon" | "cartoon+ball-and-stick" | "molecular-surface" | "gaussian-surface" | "ball-and-stick";
    residues: number[] | null;
    label: string | null;
};

export type StructureVisualization = {
    pdb: string;
    contigs: string | null;
    color: "uniform" | "chain-id" | "hydrophobicity" | "plddt" | "molecule-type" | "secondary-structure" | "residue-name" | "residue-charge";
    color_params: ColorParameters | null;
    representation_type: "cartoon" | "cartoon+ball-and-stick" | "molecular-surface" | "gaussian-surface" | "ball-and-stick";
    highlighted_selections: string[] | null;
    chains: ChainVisualization[] | null;
    docking_box?: { center: [number, number, number]; size: [number, number, number] } | null;
    trajectory?: { coordinates_base64: string; format: "xtc" } | null;
    /** User-supplied moving-to-reference rigid transform; never estimated by the viewer. */
    transform_matrix?: number[][] | null;
    pocket_atoms?: number[] | null;
    focus_atoms?: number[] | null;
    interaction_focus?: {
        atoms: number[];
        direction?: [number, number, number];
        up?: [number, number, number];
        revision: number;
    } | null;
    interaction_distances?: {
        atoms: number[];
        centers?: [[number, number, number], [number, number, number]];
        color: string;
        label: string;
        selected: boolean;
        dash_length: number;
    }[] | null;
};

export type ColorParameters = {
    value: string | null;
    palette: ColorListName | null;
};
