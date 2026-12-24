"""Correct the omitted sensory class in selected figures, with frozen results only.

This wrapper does not call any analysis function. It snapshots the historical
plotting code and all displayed input tables, then calls six plotting functions
with the complete eight-class display order. No historical file is overwritten.
"""
from __future__ import annotations

import ast
import argparse
import csv
import hashlib
import importlib.metadata
import json
import platform
import shutil
import sys
import types
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import font_manager
from matplotlib.text import Text
from PIL import Image


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parent
UPGRADE = PROJECT / "02_analysis/pure_comp_upgrade_2026-08-31"
PACKAGE = PROJECT / "03_final_package/MGD_IJMedSci_v1_2026-11-06"
STAGING = HERE / "inputs"
HISTORY = HERE / "historical_plotting"
DATE = "2026-09-01"
CLASS_ORDER = ["innate_neuroimmune", "interferon_positive_control", "adaptive_immune",
               "lipid_metabolism", "secretion_proteostasis_ER", "epithelial_barrier_wound",
               "mitochondrial_oxidative", "sensory_neuron_injury"]
NAMES = {
    "Figure_v4_3_term_atlas_topology": ("Figures", "Figure_3"),
    "Figure_v4_4_geometry_uncertainty": ("Figures", "Figure_4"),
    "Figure_v4_6_KROX20_trajectory": ("Figures", "Figure_6"),
    "Figure_v4_7_regulatory_alignment": ("Figures", "Figure_7"),
    "Figure_v4_8_clinical_resolution": ("Figures", "Figure_8"),
    "Figure_upgrade_3_UVB_multiomics": ("Figures", "Figure_5"),
    "Supplementary_Figure_S2_rebuilt_Hsd3b6": ("Supplementary_Figures", "Figure_S2"),
    "Supplementary_Figure_S3_rebuilt_cross_model": ("Supplementary_Figures", "Figure_S3"),
    "Supplementary_Figure_S4_rebuilt_boundaries": ("Supplementary_Figures", "Figure_S4"),
    "Supplementary_Figure_S7_rebuilt_exact_nulls": ("Supplementary_Figures", "Figure_S7"),
}


def regulatory_display(m, save):
    """Display only: same frozen matrices, full-width panels and wrapped labels."""
    profiles = pd.read_csv(STAGING / "tables_v3" / f"MGD_DUAL_AXIS_CLASS_PROFILES_V3_{DATE}.tsv", sep="\t")
    audit = pd.read_csv(STAGING / "tables_v4" / f"MGD_REGULATORY_ALIGNMENT_AUDIT_V4_{DATE}.tsv", sep="\t")
    best = pd.read_csv(STAGING / "tables_v4" / f"MGD_REGULATORY_BEST_MATCH_STABILITY_V4_{DATE}.tsv", sep="\t")
    spatial = pd.read_csv(m.SPATIAL, sep="\t")
    reg = profiles[profiles.profile_label.isin(m.REGULATORY)].pivot(index="profile_label", columns="module_class", values="within_profile_z").reindex(m.REGULATORY)[CLASS_ORDER]
    align = audit.pivot(index="regulatory_profile", columns="primary_family", values="cosine_similarity_8class").reindex(m.REGULATORY)[m.PRIMARY]
    best_matrix = best.pivot(index="regulatory_profile", columns="best_matching_primary_family", values="best_match_count_across_8_omissions").reindex(m.REGULATORY).fillna(0).reindex(columns=m.PRIMARY, fill_value=0)
    spatial_matrix = spatial.pivot(index="anatomical_marker_program", columns="module_class", values="spearman_rho").reindex(["lipogenic_meibocyte", "ductal_epithelial", "immune_lineage"])[CLASS_ORDER]
    fig = plt.figure(figsize=(8.2, 7.2), constrained_layout=False)
    # Neutralize the wrapper's global enlargement for this purpose-built layout.
    fig.set_size_inches(8.2, 7.2)
    boxes = [[.165,.605,.285,.335],[.655,.605,.285,.335],[.165,.16,.285,.315],[.655,.16,.285,.315]]
    regs = ["Androgen ×\ninflammation", "GLI2 activation", "KROX20 18 h", "KROX20 42 h", "KROX20 66 h", "MR × UVB"]
    classes = [m.CLASS_LABEL[x].replace("Sensory/neuron injury", "Sensory/neuron\ninjury") for x in CLASS_ORDER]
    matrices = [reg, align, best_matrix, spatial_matrix]
    cbar_labels = ["Within-profile z", "Eight-class cosine", "Best match across 8 omissions", "Spearman rho"]
    opts = [dict(cmap="RdBu_r", center=0, vmin=-2.2, vmax=2.2),
            dict(cmap="RdBu_r", center=0, vmin=-1, vmax=1),
            dict(cmap="Blues", vmin=0, vmax=8),
            dict(cmap="RdBu_r", center=0, vmin=-.8, vmax=.8)]
    for i, (box, matrix, opt) in enumerate(zip(boxes, matrices, opts)):
        ax = fig.add_axes(box)
        cax = fig.add_axes([box[0]+box[2]+.012, box[1]+.04, .012, box[3]-.08])
        sns.heatmap(matrix, ax=ax, cbar_ax=cax, annot=i>0, fmt=".0f" if i==2 else ".2f",
                    annot_kws={"fontsize":7.5}, linewidths=.35, linecolor="white", **opt)
        cax.set_ylabel(cbar_labels[i], fontsize=7.5)
        ax.set_xticklabels(classes if i in [0,3] else m.PRIMARY_LABELS, rotation=45, ha="right", fontsize=7.5)
        ax.set_yticklabels(regs if i<3 else ["Lipogenic\nmeibocyte", "Ductal\nepithelium", "Immune lineage"], rotation=0, fontsize=7.5)
        ax.set_xlabel(""); ax.set_ylabel("")
        ax.tick_params(length=0)
        ax.text(-.16,1.06,"ABCD"[i],transform=ax.transAxes,weight="bold",fontsize=11)
    minimum = audit["BH_qvalue_30_alignment_tests"].min()
    fig.text(.165,.035,f"No alignment survived BH correction across 30 tests; minimum q={minimum:.3f}",fontsize=7.5)
    save(fig,"Figure_v4_7_regulatory_alignment")


def hsd_display(m, save):
    """Same source-level panels, with 38 genes given a full-height axis."""
    up=pd.read_excel(m.ORIGINAL_XLSX,sheet_name="Hsd3b6_FDR_UP")
    down=pd.read_excel(m.ORIGINAL_XLSX,sheet_name="Hsd3b6_FDR_DOWN")
    profile=pd.read_csv(m.V3/f"MGD_DUAL_AXIS_CLASS_PROFILES_V3_{DATE}.tsv",sep="\t")
    hsd=profile[profile.profile_label.eq("Hsd3b6_loss")].set_index("module_class").reindex(CLASS_ORDER)
    fig=plt.figure(figsize=(8.2,7.5));fig.set_size_inches(8.2,7.5)
    a=fig.add_axes([.14,.11,.32,.82]);b=fig.add_axes([.68,.70,.28,.23]);c=fig.add_axes([.68,.415,.28,.23]);d=fig.add_axes([.68,.10,.28,.25])
    genes=pd.concat([up,down]).sort_values("log2FoldChange"); y=np.arange(len(genes));colors=[m.COLORS["red"] if v>0 else m.COLORS["blue"] for v in genes.log2FoldChange]
    a.hlines(y,0,genes.log2FoldChange,color=colors,lw=1);a.scatter(genes.log2FoldChange,y,s=16,color=colors)
    a.set_yticks(y,genes.Gene,fontsize=7.5);a.axvline(0,color="#888888",lw=.6);a.set_xlabel("Hsd3b6-KO log2 fold change")
    for ax,df,color,panel in [(b,up,m.COLORS["red"],"B"),(c,down,m.COLORS["blue"],"C")]:
        ax.scatter(df.log2FoldChange,-np.log10(df.adj_pvalue),color=color,s=16)
        ax.set_xlabel("log2 fold change");ax.set_ylabel("-log10 FDR q")
        select=df.nlargest(4,"log2FoldChange") if panel=="B" else df.nsmallest(3,"adj_pvalue")
        for j,(_,row) in enumerate(select.iterrows()):
            ax.annotate(row.Gene,(row.log2FoldChange,-np.log10(row.adj_pvalue)),xytext=(3,3+4*(j%2)),textcoords="offset points",fontsize=7.5)
        ax.margins(x=.12,y=.15)
    vals=hsd.within_profile_z; yy=np.arange(8);d.barh(yy,vals,color=[m.COLORS["red"] if v>0 else m.COLORS["blue"] for v in vals])
    d.set_yticks(yy,[m.CLASS_LABEL[x].replace("Sensory/neuron injury","Sensory/neuron\ninjury") for x in CLASS_ORDER],fontsize=7.5);d.axvline(0,color="#888888",lw=.6);d.invert_yaxis();d.set_xlabel("Within-profile class z")
    for ax,panel in zip([a,b,c,d],"ABCD"):
        sns.despine(ax=ax);ax.text(-.23,1.055,panel,transform=ax.transAxes,weight="bold",fontsize=11)
    save(fig,"Supplementary_Figure_S2_rebuilt_Hsd3b6")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def snapshot(source: Path, target: Path, rows: list[dict]) -> None:
    if not source.is_file():
        raise FileNotFoundError(source)
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists() and sha(source) != sha(target):
        raise RuntimeError(f"Frozen snapshot changed: {target}")
    if not target.exists():
        shutil.copy2(source, target)
    rows.append({"relative_path": str(target.relative_to(HERE)).replace("\\", "/"),
                 "source_path": str(source), "bytes": target.stat().st_size,
                 "sha256": sha(target), "snapshot_date": "2026-11-06"})


def load_without_mkdir(path: Path, name: str):
    """Suppress historical import-time mkdir only; all plotting functions are unchanged."""
    tree = ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))
    tree.body = [n for n in tree.body if not (isinstance(n, ast.Expr)
                  and isinstance(n.value, ast.Call) and isinstance(n.value.func, ast.Attribute)
                  and n.value.func.attr == "mkdir")]
    module = types.ModuleType(name)
    module.__file__ = str(path)
    sys.modules[name] = module
    exec(compile(tree, str(path), "exec"), module.__dict__)
    return module


def main() -> None:
    global PACKAGE
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline",action="store_true",help="Replay only the archived local snapshots")
    parser.add_argument("--output-dir",type=Path,help="Output package root containing Figures and Supplementary_Figures")
    parser.add_argument("--only",choices=["S4","S7","qa_fixes"],help="Re-export only explicitly named displays")
    args=parser.parse_args()
    if args.output_dir is not None: PACKAGE=args.output_dir.resolve()
    HISTORY.mkdir(parents=True, exist_ok=True)
    rows = []
    if args.offline:
        with (HERE/"input_snapshot_manifest.csv").open(encoding="utf-8",newline="") as f:
            rows=list(csv.DictReader(f))
        for row in rows:
            if sha(HERE/row["relative_path"]) != row["sha256"]:
                raise RuntimeError(f"Snapshot checksum mismatch: {row['relative_path']}")
    else:
        for script in ["make_upgrade_figures.py", "make_enriched_figures_v4.py"]:
            snapshot(UPGRADE / "scripts" / script, HISTORY / script, rows)

    # These are immutable result tables. Snapshot all three result-table directories
    # to preserve the exact dynamic KROX20 gene-effect input set as well.
    if not args.offline:
        for folder in ["tables", "tables_v3", "tables_v4"]:
            for source in sorted((UPGRADE / "results" / folder).rglob("*.tsv")):
                snapshot(source, STAGING / folder / source.relative_to(UPGRADE / "results" / folder), rows)
    phase = ROOT / "00_Cross_Project_Integration/osfu_redesign_preflight_2026-08-25/phase0_5"
    spatial = phase / "results/tables/pure_comp_c4/C4_MG_SPATIAL_CLASS_MARKER_CORRELATIONS_2026-08-27.tsv"
    if not args.offline:
        snapshot(spatial, STAGING / "C4_MG_SPATIAL_CLASS_MARKER_CORRELATIONS_2026-08-27.tsv", rows)
    original = PROJECT / "01_working/final_build/MGD_CoreBranch_BiologyDirect_v1.1.0_FINAL_SUBMISSION_READY_FINAL/Additional_file_3.xlsx"
    if not args.offline:
        snapshot(original, STAGING / "Original_Additional_file_3.xlsx", rows)
        snapshot(phase / "results/tables/pure_comp_c2/C2_CONTRAST_CLASS_EFFECTS_2026-08-27.tsv", STAGING / "C2_CONTRAST_CLASS_EFFECTS_2026-08-27.tsv", rows)
        snapshot(phase / "results/tables/module_prerank_extended/FROZEN_MODULE_PRERANK_RESULTS_2026-08-25.tsv", STAGING / "FROZEN_MODULE_PRERANK_RESULTS_2026-08-25.tsv", rows)
    manifest = HERE / "input_snapshot_manifest.csv"
    with manifest.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)

    base = load_without_mkdir(HISTORY / "make_upgrade_figures.py", "make_upgrade_figures")
    m = load_without_mkdir(HISTORY / "make_enriched_figures_v4.py", "ijms_historical_figures_v4")
    for mod in [base, m]:
        mod.ROOT = ROOT
        mod.MGD = PROJECT
        mod.UPGRADE = UPGRADE
        mod.FIGURES = HERE / "unpublished_export_staging"
        mod.CLASS_ORDER = CLASS_ORDER.copy()
        mod.CLASS_LABEL = dict(mod.CLASS_LABEL, sensory_neuron_injury="Sensory/neuron injury")
    m.BASE_TABLES = STAGING / "tables"
    m.V3 = STAGING / "tables_v3"
    m.V4 = STAGING / "tables_v4"
    m.SPATIAL = STAGING / "C4_MG_SPATIAL_CLASS_MARKER_CORRELATIONS_2026-08-27.tsv"
    m.ORIGINAL_XLSX = STAGING / "Original_Additional_file_3.xlsx"
    base.TABLES = STAGING / "tables"
    base.C2 = STAGING / "C2_CONTRAST_CLASS_EFFECTS_2026-08-27.tsv"
    base.EXISTING = STAGING / "FROZEN_MODULE_PRERANK_RESULTS_2026-08-25.tsv"
    if not hasattr(pd.DataFrame, "applymap"):
        pd.DataFrame.applymap = pd.DataFrame.map
    for filename in ["arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"]:
        p = (Path(__import__("os").environ.get("WINDIR", ".")) / "Fonts") / filename
        if p.exists(): font_manager.fontManager.addfont(str(p))
    m.setup()
    plt.rcParams.update({"font.family": "Arial", "font.size": 8,
                         "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                         "legend.fontsize": 7.5, "pdf.fonttype": 42,
                         "svg.fonttype": "none"})
    # Raise historically undersized labels and enlarge canvases for the extra class.
    old_set_fontsize = Text.set_fontsize
    def set_fontsize(self, size):
        if isinstance(size, (int, float)): size = max(7.5, size)
        return old_set_fontsize(self, size)
    Text.set_fontsize = set_fontsize
    old_figure, old_subplots = plt.figure, plt.subplots
    def figure(*args, **kwargs):
        if "figsize" in kwargs:
            w, h = kwargs["figsize"]
            kwargs["figsize"] = (max(8.2, w * 1.14), h * 1.15)
        return old_figure(*args, **kwargs)
    plt.figure = figure

    exports = []
    def save(fig, stem):
        if stem == "Supplementary_Figure_S6_rebuilt_bootstrap":
            # The historical joint function also constructs S6. Do not export it.
            plt.close(fig)
            return
        if stem not in NAMES:
            raise RuntimeError(f"Out-of-scope figure requested: {stem}")
        folder, name = NAMES[stem]
        if stem == "Supplementary_Figure_S7_rebuilt_exact_nulls":
            for ax,panel in zip(fig.axes[:3],"ABC"):
                ax.text(-.14,1.12,panel,transform=ax.transAxes,fontsize=11,weight="bold",va="top")
        # Layout-only repairs of inherited annotations; no numeric value changes.
        if stem == "Figure_v4_4_geometry_uncertainty":
            for ax in fig.axes:
                for text in list(ax.texts):
                    if "occupancy fails" in text.get_text().lower():
                        text.remove()
        if stem == "Figure_v4_6_KROX20_trajectory":
            effect=pd.concat([pd.read_csv(p,sep="\t") for p in sorted((m.BASE_TABLES/"gene_effects").glob("GSE288952*.tsv"))],ignore_index=True)
            raw=effect.pivot(index="gene",columns="contrast",values="effect")
            raw.columns=[x.replace("KROX20_vs_GFP_","") for x in raw.columns]
            for ax in fig.axes:
                genes=[t.get_text() for t in ax.get_yticklabels()]
                if "AWAT2" in genes and "CXCL5" in genes:
                    times=[t.get_text() for t in ax.get_xticklabels()]
                    for text in ax.texts:
                        x,y=text.get_position()
                        col,row=int(np.floor(x)),int(np.floor(y))
                        if 0<=row<len(genes) and 0<=col<len(times) and text.get_text()!="C":
                            text.set_text(f"{raw.loc[genes[row],times[col]]:.2f}")
                if ax.get_ylabel() == "Mean log2 FC":
                    ax.set_ylim(-1.35,1.0)
                    for text in ax.texts:
                        if text.get_text().startswith("P="):
                            text.set_y(-1.23); text.set_va("bottom")
                    handles,labels=ax.get_legend_handles_labels()
                    ax.legend(handles,labels,loc="upper left",bbox_to_anchor=(.08,1.08),ncol=2,frameon=False,fontsize=7.5,handlelength=1)
        if stem == "Figure_v4_8_clinical_resolution":
            for ax in fig.axes:
                if ax.get_xlabel() == "Age/sex-adjusted NES":
                    ax.set_xlim(-1.65,3.1)
                    for text in ax.texts:
                        if text.get_text().startswith("q"):
                            text.set_x(3.0); text.set_ha("right")
                if ax.get_xlabel() == "Gene-level age/sex-adjusted t statistic":
                    for text in ax.texts:
                        if text.get_text().startswith("0/19,593"):
                            text.set_text("0/19,593 genes at BH q<0.05; minimum q=0.942")
                            text.set_position((0,1.04));text.set_va("bottom")
                if ax.get_ylabel() == "Frozen sample score":
                    for text in ax.texts:
                        if text.get_text().startswith("age/sex"):
                            text.set_transform(ax.get_xaxis_transform());text.set_y(1.02);text.set_va("bottom")
                    handles,labels=ax.get_legend_handles_labels()
                    ax.legend(handles[:2],labels[:2],frameon=False,loc="upper center",bbox_to_anchor=(.5,-.075),ncol=2,fontsize=7.5)
        if stem == "Supplementary_Figure_S3_rebuilt_cross_model":
            for ax in fig.axes:
                for text in ax.texts:
                    if text.get_text().startswith("red: Awat2"):
                        text.set_position((0,1.015));text.set_va("bottom")
        target = PACKAGE / folder
        target.mkdir(parents=True, exist_ok=True)
        for ext in ["png", "tiff", "pdf", "svg"]:
            kw = {"dpi": 600, "bbox_inches": "tight", "facecolor": "white"}
            if ext == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
            path = target / f"{name}.{ext}"
            fig.savefig(path, **kw)
            if ext == "tiff":
                with Image.open(path) as im:
                    im.convert("RGB").save(path, compression="tiff_lzw", dpi=(600, 600))
            exports.append({"file": str(path.relative_to(PACKAGE)), "bytes": path.stat().st_size,
                            "sha256": sha(path), "historical_source_stem": stem})
        plt.close(fig)
    m.save = save
    base.save = save
    if args.only == "qa_fixes":
        np.random.seed(20261106);m.main_figure_4_uncertainty()
        np.random.seed(20261106);m.main_figure_6_krox20()
    if args.only == "S7":
        np.random.seed(20261106);m.supplementary_figure_6_and_7()
    if args.only is None:
        np.random.seed(20261106);m.main_figure_4_uncertainty()
        np.random.seed(20261106);m.main_figure_3_term_atlas()
        np.random.seed(20261106);m.main_figure_6_krox20()
        np.random.seed(20261106);regulatory_display(m,save)
        np.random.seed(20261106);m.main_figure_8_clinical()
        np.random.seed(20261106);hsd_display(m,save)
    old_read_csv=pd.read_csv
    def read_without_obsolete_clinical(*args,**kwargs):
        frame=old_read_csv(*args,**kwargs)
        if args and Path(args[0]).name=="OCULAR_CONTEXT_DUAL_AXIS_SPECIFICITY_2026-08-31.tsv":
            frame=frame[~frame["dataset"].eq("GSE17822")].copy()
        return frame
    pd.read_csv=read_without_obsolete_clinical
    if args.only in [None,"S4"]:
        np.random.seed(20261106);m.supplementary_figure_4()
    pd.read_csv=old_read_csv
    if args.only is None:
        np.random.seed(20261106);base.figure3_uvb_multiomics()
    old_read_excel=pd.read_excel
    def read_mouse_only(*args,**kwargs):
        frame=old_read_excel(*args,**kwargs)
        if kwargs.get("sheet_name")=="GSEA_main":
            frame=frame[frame["Dataset"].eq("Mouse Awat2")].copy()
        return frame
    if args.only is None:
        pd.read_excel=read_mouse_only
        np.random.seed(20261106);m.supplementary_figure_3()
        pd.read_excel=old_read_excel
        np.random.seed(20261106);m.supplementary_figure_6_and_7()

    # Partial re-exports replace only their own hash rows and retain all other exports.
    if args.only and (HERE/"export_manifest.json").exists():
        previous=json.loads((HERE/"export_manifest.json").read_text())["exports"]
        changed={row["file"] for row in exports}
        exports=[row for row in previous if row["file"] not in changed]+exports
    (HERE / "export_manifest.json").write_text(json.dumps({
        "date": "2026-11-06", "class_order": CLASS_ORDER,
        "change": "Restore sensory_neuron_injury displays; omit obsolete Human MGD rows from S3A and S4A-B; repair inherited label placement; annotate Figure6C with unclipped values; remove overlapping Figure4D note; label S7 panels ABC",
        "statistics_recomputed": False, "input_tables_modified": False,
        "generative_images_used": False, "data_driven": True,
        "plotting_entry_points": {"Figure_3":"historical main_figure_3_term_atlas", "Figure_4":"historical main_figure_4_uncertainty; overlap note removed",
             "Figure_5":"historical figure3_uvb_multiomics", "Figure_6":"historical main_figure_6_krox20",
             "Figure_7":"regulatory_display using frozen matrices", "Figure_8":"historical main_figure_8_clinical",
             "Figure_S2":"hsd_display using frozen tables", "Figure_S3":"historical supplementary_figure_3 with obsolete clinical rows excluded",
             "Figure_S4":"historical supplementary_figure_4 with obsolete clinical row excluded",
             "Figure_S7":"historical supplementary_figure_6_and_7; S6 output suppressed; S7 ABC labels added"},
        "exports": exports}, indent=2), encoding="utf-8")
    env = {"python": sys.version, "platform": platform.platform(),
           "arial": font_manager.findfont("Arial", fallback_to_default=False)}
    for pkg in ["matplotlib", "numpy", "pandas", "seaborn", "Pillow"]:
        env[pkg] = importlib.metadata.version(pkg)
    (HERE / "environment.json").write_text(json.dumps(env, indent=2), encoding="utf-8")
    print(json.dumps({"outputs": len(exports), "snapshot_files": len(rows), "package": str(PACKAGE)}))


if __name__ == "__main__":
    main()
