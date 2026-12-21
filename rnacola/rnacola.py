"""RNA-lamp spatial RNA colocalization analysis utilities.

This refactor keeps the original ``rnalamp`` class and its main public methods,
while separating validation, parsing, analysis, and plotting responsibilities.
"""



import csv
import os
from typing import Any, Iterable, Mapping

import anndata as ad
import igraph as ig
import leidenalg as la
import matplotlib.pyplot as plt
import networkx as nx
import seaborn as sns
from scipy.sparse import csr_matrix
from scipy.stats import fisher_exact
from spatialdata import SpatialData
from statsmodels.stats.multitest import multipletests
from suds.client import Client
from pathlib import Path

from shapely import points, union_all, distance
from .lscore import compute_gene_location
import numpy as np
import pandas as pd
import shapely

from shapely.geometry import (
    Polygon,
    MultiPolygon,
    LineString,
    MultiLineString,
    LinearRing,
    GeometryCollection,
)
#%%
import numpy as np
import pandas as pd
import shapely

# ---------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------

DAVID_WSDL = (
    "https://davidbioinformatics.nih.gov/"
    "webservice/services/DAVIDWebService?wsdl"
)
DAVID_ENDPOINT = (
    "https://davidbioinformatics.nih.gov/"
    "webservice/services/"
    "DAVIDWebService.DAVIDWebServiceHttpSoap11Endpoint"
)
DEFAULT_GO_CATEGORIES = "GOTERM_BP_DIRECT,GOTERM_CC_DIRECT,GOTERM_MF_DIRECT"
COMMUNITY_ENRICHMENT_COLUMNS = [
    "community",
    "comm_size",
    "target_in_comm",
    "target_fraction",
    "expected_target",
    "enrichment",
    "odds_ratio",
    "p_value",
    "p_adjusted",
    "enriched",
]


# ---------------------------------------------------------------------
# General helpers
# ---------------------------------------------------------------------

def _as_gene_set(genes: Iterable[str] | None) -> set[str]:
    """Convert an iterable of gene identifiers to a set."""
    if genes is None:
        return set()
    return {str(gene) for gene in genes if pd.notna(gene)}


def _safe_float(value: Any, *, none_values: tuple[str, ...] = ("", "None", "NA")):
    """Convert a tabular value to float; return None for configured null values."""
    if value is None or str(value).strip() in none_values:
        return None
    return float(value)


# ---------------------------------------------------------------------
# Statistical analysis
# ---------------------------------------------------------------------

def location_enrichment(
    communities: Mapping[Any, Iterable[str]],
    target_genes: Iterable[str],
    alternative: str = "greater",
    fdr_method: str = "fdr_bh",
) -> pd.DataFrame:
    """Tests whether a target gene set is enriched in each community.

    For every community, builds a 2x2 contingency table (in/out of the
    community x target/non-target) and runs a Fisher exact test. The
    background is the union of all genes across ``communities``; target genes
    outside that union are ignored. P-values are corrected across communities
    with ``fdr_method``, and ``enriched`` is True when the adjusted p-value is
    below 0.05 and the odds ratio exceeds 1.

    Args:
        communities: Mapping ``community_id -> iterable of gene names``.
        target_genes: Genes belonging to the set under test, typically the
            marker genes of one subcellular region.
        alternative: Alternative hypothesis for the Fisher test, either
            ``"greater"`` (enrichment), ``"less"``, or ``"two-sided"``.
        fdr_method: Multiple-testing correction passed to
            ``statsmodels.stats.multitest.multipletests``.

    Returns:
        DataFrame with one row per community and the columns
        ``COMMUNITY_ENRICHMENT_COLUMNS``, sorted by adjusted p-value. Empty
        (with those columns) when no valid test can be performed.

    Examples:
        Test whether nucleus marker genes concentrate in any community::

            table = location_enrichment(
                communities=rdata.gene_colocation_community,
                target_genes=nucleus_markers,
            )
    """
    community_sets = {
        community_id: _as_gene_set(genes)
        for community_id, genes in communities.items()
    }
    all_genes = set().union(*community_sets.values()) if community_sets else set()
    target_set = _as_gene_set(target_genes) & all_genes

    if not all_genes or not target_set:
        return pd.DataFrame(columns=COMMUNITY_ENRICHMENT_COLUMNS)

    total_genes = len(all_genes)
    target_total = len(target_set)
    background_fraction = target_total / total_genes

    results = []
    for community_id, community_genes in community_sets.items():
        if not community_genes:
            continue

        overlap = len(community_genes & target_set)
        community_size = len(community_genes)

        # Fisher's exact test: rows = in/out community; columns = target/non-target.
        a = overlap
        b = community_size - overlap
        c = target_total - overlap
        d = total_genes - a - b - c

        if min(a, b, c, d) < 0:
            raise ValueError(
                f"Invalid Fisher contingency table for community {community_id}: "
                f"{[[a, b], [c, d]]}"
            )

        odds_ratio, p_value = fisher_exact(
            [[a, b], [c, d]],
            alternative=alternative,
        )
        expected_target = community_size * background_fraction

        results.append({
            "community": community_id,
            "comm_size": community_size,
            "target_in_comm": overlap,
            "target_fraction": overlap / community_size,
            "expected_target": expected_target,
            "enrichment": (
                overlap / expected_target if expected_target > 0 else np.nan
            ),
            "odds_ratio": odds_ratio,
            "p_value": p_value,
        })

    result = pd.DataFrame(results)
    if result.empty:
        return pd.DataFrame(columns=COMMUNITY_ENRICHMENT_COLUMNS)

    result["p_adjusted"] = multipletests(
        result["p_value"],
        method=fdr_method,
    )[1]
    result["enriched"] = (
        (result["p_adjusted"] < 0.05)
        & (result["odds_ratio"] > 1)
    )

    return (
        result.sort_values(
            ["p_adjusted", "odds_ratio"],
            ascending=[True, False],
        )
        .reset_index(drop=True)
    )


# ---------------------------------------------------------------------
# Main object
# ---------------------------------------------------------------------

class RNAcola(SpatialData):
    """SpatialData extension for RNA colocalization analysis.

    Extends ``SpatialData`` with gene colocalization graph construction,
    community detection, GO enrichment, and subcellular-region enrichment
    workflows.

    Pipeline (Stage 2). Steps 1-4 are ordered and each one writes state the
    next step reads, so they must be called in sequence::

        read_clscore(file)
            -> self.gene_colocation_info: {observe_gene: {reference_gene: stats}}
        build_gene_colocation_communities(pval_threshold, resolution, random_seed)
            -> returns {community_id: [gene, ...]}  (also sets .gene_colocation_graph)
        community_enrich_region(gene_loc_file)
            -> returns {community_id: {region: p_value}}  (also sets .community_enrich_data)
        draw_community_enrich(...)
            -> returns (fig, ax); reads .community_enrich_data

        run_david_go(gene_list, email)  -> DataFrame of GO terms   (independent)
        draw_go_plot(go_df)             -> (fig, ax)               (reads go_df)
        save_communities(output_dir)    -> writes TSV edge lists   (needs step 2)
        compute_cell_lscore(...)        -> AnnData in .tables      (independent)
        calculate_gene_line_enrichment(...) -> DataFrame           (independent)

    Calling a dependent step before its prerequisite raises ``ValueError``
    with a message naming the method to run first.

    Attributes:
        cell_attrs: Per-cell attribute dictionaries keyed by cell ID.
        adjacency_matrix: Adjacency matrices keyed by name.
        gene_colocation_info: Nested mapping
            ``observe_gene -> reference_gene -> stats`` holding colocalization
            statistics read from a clscore file.
        gene_colocation_graph: Undirected NetworkX graph of significant
            gene-gene colocalization pairs, or ``None`` before building.
        gene_colocation_community: Mapping ``community_id -> [gene, ...]``.
        gene_colocation_pval_threshold: P-value threshold used when building
            the colocalization graph, or ``None`` if not yet built.
        g_ig: igraph representation of the colocalization graph.
        partition: Leiden partition object returned by ``leidenalg``.
        community_ids: Community membership list aligned with graph vertices.
        community_enrich_data: Mapping
            ``community_id -> {region: p_value}`` from region enrichment.
    """


    def __init__(self, *args, colocation=None, **kwargs):
        """Initializes RNAcola and its analysis state containers.

        Args:
            *args: Positional arguments forwarded to ``SpatialData``.
            colocation: Reserved for future colocalization configuration;
                currently unused.
            **kwargs: Keyword arguments forwarded to ``SpatialData``.
        """

        super().__init__(*args, **kwargs)

        self.cell_attrs: dict[str, dict[str, Any]] = {}
        self.adjacency_matrix: dict[str, Any] = {}

        self.gene_colocation_info: dict[str, dict[str, dict[str, Any]]] = {}
        self.gene_colocation_graph: nx.Graph | None = None
        self.gene_colocation_community: dict[int, list[str]] = {}
        self.gene_colocation_pval_threshold: float | None = None

        self.g_ig: ig.Graph | None = None
        self.partition = None
        self.community_ids: list[int] = []

        self.community_enrich_data: dict[Any, dict[str, float]] = {}

    # -----------------------------------------------------------------
    # 1. Colocalization score input
    # -----------------------------------------------------------------

    def read_clscore(self, input_file: str | os.PathLike) -> None:
        """Reads a tab-separated clscore file into ``gene_colocation_info``.

        Parses each row of the clscore table and stores per-pair statistics
        under ``self.gene_colocation_info[observe_gene][reference_gene]``.
        Rows with empty gene names are skipped.

        Args:
            input_file: Path to the tab-separated clscore file. Must contain
                the columns ``observe_gene``, ``reference_gene``, ``p_value``,
                ``min_p_value``, ``effect_area``, ``last_intersection``,
                ``max_enrichment``, ``max_z_score``,
                ``max_enrichment_radius``, and ``max_z_radius``.

        Raises:
            ValueError: If the file is empty, has no header, or is missing
                any required column.
        """
        required_columns = {
            "observe_gene",
            "reference_gene",
            "p_value",
            "min_p_value",
            "effect_area",
            "last_intersection",
            "max_enrichment",
            "max_z_score",
            "max_enrichment_radius",
            "max_z_radius",
        }

        with open(input_file, "r", newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise ValueError("The clscore file is empty or has no header.")

            missing = required_columns - set(reader.fieldnames)
            if missing:
                raise ValueError(
                    f"Missing required clscore columns: {sorted(missing)}"
                )

            for line_number, row in enumerate(reader, start=2):
                observe_gene = row["observe_gene"].strip()
                reference_gene = row["reference_gene"].strip()
                if not observe_gene or not reference_gene:
                    continue

                self.gene_colocation_info.setdefault(observe_gene, {})[
                    reference_gene
                ] = {
                    "p_value": _safe_float(row["p_value"]),
                    "min_p_value": _safe_float(row["min_p_value"]),
                    "effect_area": _safe_float(row["effect_area"]),
                    "last_intersection": _safe_float(
                        row["last_intersection"]
                    ),
                    "max_enrichment": _safe_float(row["max_enrichment"]),
                    "max_z_score": _safe_float(row["max_z_score"]),
                    "max_enrichment_radius": _safe_float(
                        row["max_enrichment_radius"]
                    ),
                    "max_z_radius": _safe_float(row["max_z_radius"]),
                }

    # -----------------------------------------------------------------
    # 2. Graph construction and community detection
    # -----------------------------------------------------------------

    def build_gene_colocation_communities(
        self,
        pval_threshold: float = 0.05,
        resolution: float = 1.0,
        random_seed: int = 42,
    ) -> dict[int, list[str]]:
        """Builds a colocalization graph and detects communities via Leiden.

        An edge is added for every gene pair whose colocalization p-value is
        below ``pval_threshold`` (self-loops excluded, non-finite p-values
        skipped). Leiden community detection is then run on the resulting
        undirected graph.

        Args:
            pval_threshold: Maximum p-value for an edge to be included.
                Must lie in the interval ``(0, 1]``.
            resolution: Resolution parameter for Leiden modularity. Must be
                positive.
            random_seed: Seed passed to Leiden for reproducibility.

        Returns:
            Mapping ``community_id -> [gene, ...]`` for the detected
            communities. Empty if the graph has no nodes.

        Raises:
            ValueError: If ``pval_threshold`` or ``resolution`` is out of
                range.
        """
        if not 0 < pval_threshold <= 1:
            raise ValueError("pval_threshold must be in the interval (0, 1].")
        if resolution <= 0:
            raise ValueError("resolution must be positive.")

        graph = nx.Graph()

        for observe_gene, references in self.gene_colocation_info.items():
            for reference_gene, info in references.items():
                p_value = info['p_value']
                if p_value is None or not np.isfinite(p_value):
                    continue
                if p_value >= pval_threshold or observe_gene == reference_gene:
                    continue

                graph.add_edge(
                    observe_gene,
                    reference_gene,
                )

        self.gene_colocation_graph = graph
        self.gene_colocation_pval_threshold = pval_threshold

        # An empty graph cannot be passed to Leiden.
        if graph.number_of_nodes() == 0:
            self.gene_colocation_community = {}
            self.g_ig = ig.Graph()
            self.partition = None
            self.community_ids = []
            return self.gene_colocation_community

        print("Running Leiden community detection...")

        igraph_graph = ig.Graph.TupleList(
            graph.edges(data=False),
            directed=False,
        )

        partition = la.find_partition(
            igraph_graph,
            la.RBConfigurationVertexPartition,
            resolution_parameter=resolution,
            seed=random_seed,
        )

        communities: dict[int, list[str]] = {}
        for gene, community_id in zip(
            igraph_graph.vs["name"],
            partition.membership,
        ):
            communities.setdefault(community_id, []).append(gene)

        self.gene_colocation_community = communities
        self.g_ig = igraph_graph
        self.partition = partition
        self.community_ids = list(partition.membership)

        print(f"Detected {len(communities)} communities.")
        return communities

    # -----------------------------------------------------------------
    # 3. DAVID GO enrichment
    # -----------------------------------------------------------------

    def run_david_go(
        self,
        gene_list: Iterable[str],
        email: str,
        gene_id_type: str = "ENSEMBL_GENE_ID",
        list_name: str = "my_gene_list",
        categories: str = DEFAULT_GO_CATEGORIES,
        pval_threshold: float = 0.1,
        min_gene_count: int = 2,
        timeout: int = 120,
    ) -> pd.DataFrame:
        """Submits genes to DAVID and returns the GO chart report.

        Authenticates with DAVID, uploads the gene list, selects the requested
        categories, and retrieves the GO chart report. A derived column
        ``neg_log10_benjamini`` is added to support downstream plotting.

        Args:
            gene_list: Iterable of gene identifiers. Duplicates, NaN values,
                and blank strings are removed before submission.
            email: DAVID-registered email used for authentication.
            gene_id_type: DAVID identifier type, e.g. ``"ENSEMBL_GENE_ID"``.
            list_name: Name assigned to the uploaded gene list on DAVID.
            categories: DAVID category string; defaults to
                ``DEFAULT_GO_CATEGORIES``.
            pval_threshold: P-value threshold passed to
                ``getChartReport``; terms above it are not returned.
            min_gene_count: Minimum gene count per term.
            timeout: SOAP client timeout in seconds.

        Returns:
            DataFrame of GO terms with the standard DAVID chart columns plus
            ``neg_log10_benjamini``. Empty (with the derived column present)
            if DAVID returns no terms.

        Raises:
            ValueError: If ``gene_list`` is empty after cleaning or ``email``
                is empty.
            RuntimeError: If DAVID authentication fails.

        Examples:
            Enrich the genes of community 1 and keep terms with p < 0.05::

                go_df = rdata.run_david_go(
                    gene_list=ensg_list,
                    email="you@example.com",
                    pval_threshold=0.05,
                )
        """
        genes_list = list(dict.fromkeys(
            str(gene).strip()
            for gene in gene_list
            if pd.notna(gene) and str(gene).strip()
        ))
        if not genes_list:
            raise ValueError("gene_list is empty.")
        if not email:
            raise ValueError("A DAVID registered email is required.")

        print(f"Input genes: {len(genes_list)}")

        client = Client(DAVID_WSDL, timeout=timeout)
        client.wsdl.services[0].setlocation(DAVID_ENDPOINT)

        authenticated = client.service.authenticate(email)
        if not authenticated:
            raise RuntimeError(
                "DAVID authentication failed. Check the email and service status."
            )

        mapped = client.service.addList(
            ",".join(genes_list),
            gene_id_type,
            list_name,
            0,
        )
        print("Mapped genes:", mapped)

        client.service.setCategories(categories)
        chart = client.service.getChartReport(
            pval_threshold,
            min_gene_count,
        )

        columns = [
            "categoryName",
            "termName",
            "listHits",
            "percent",
            "ease",
            "geneIds",
            "listTotals",
            "popHits",
            "popTotals",
            "foldEnrichment",
            "bonferroni",
            "benjamini",
            "afdr",
        ]
        rows = [
            {column: getattr(row, column, None) for column in columns}
            for row in (chart or [])
            if row is not None
        ]

        result = pd.DataFrame(rows, columns=columns)
        if result.empty:
            result["neg_log10_benjamini"] = pd.Series(dtype=float)
            return result

        adjusted_p = pd.to_numeric(
            result["benjamini"],
            errors="coerce",
        ).clip(lower=1e-300)
        result["neg_log10_benjamini"] = -np.log10(adjusted_p)

        print(f"DAVID returned {len(result)} GO terms.")
        return result

    # -----------------------------------------------------------------
    # 4. GO visualization
    # -----------------------------------------------------------------

    @staticmethod
    def draw_go_plot(
        go_df: pd.DataFrame,
        title: str = "GO",
        color: str = "aquamarine",
        figsize: tuple[float, float] = (7, 3),
        save_path: str | os.PathLike | None = None,
        top_n: int = 10,
    ):
        """Draws the top GO terms ranked by Benjamini-adjusted p-value.

        Sorts ``go_df`` by ``benjamini`` ascending and plots a horizontal bar
        chart of ``neg_log10_benjamini`` for the top ``top_n`` terms. Term
        labels are drawn inside the axes as text. If no terms remain, a
        placeholder message is drawn instead.

        Args:
            go_df: GO results table produced by :meth:`run_david_go`. Must
                contain ``popHits``, ``benjamini``, ``neg_log10_benjamini``,
                and ``termName``.
            title: Title prefix used in the plot title.
            color: Bar fill color.
            figsize: Figure size in inches.
            save_path: Optional path; if given, the figure is saved at 300 dpi.
            top_n: Number of top terms to display.

        Returns:
            A tuple ``(fig, ax)`` of the Matplotlib figure and axes.

        Raises:
            ValueError: If ``go_df`` lacks any required column.

        Examples:
            Plot the ten most significant terms of a DAVID result::

                go_df = rdata.run_david_go(ensg_list, "you@example.com")
                rdata.draw_go_plot(go_df, title="comm.1 go", top_n=10)
        """
        required = {"popHits", "benjamini", "neg_log10_benjamini", "termName"}
        missing = required - set(go_df.columns)
        if missing:
            raise ValueError(f"go_df is missing columns: {sorted(missing)}")

        plot_df = go_df.copy()

        plot_df["benjamini"] = pd.to_numeric(
            plot_df["benjamini"],
            errors="coerce",
        )
        plot_df = (
            plot_df.sort_values("benjamini")
            .head(top_n)
            .reset_index(drop=True)
        )

        fig, ax = plt.subplots(figsize=figsize)
        if plot_df.empty:
            ax.text(
                0.5, 0.5, "No GO terms pass the filter",
                ha="center", va="center",
                transform=ax.transAxes,
            )
            ax.set_axis_off()
        else:
            ax.barh(
                np.arange(len(plot_df)),
                plot_df["neg_log10_benjamini"],
                color=color,
            )
            ax.set_yticks([])
            ax.invert_yaxis()

            for index, row in plot_df.iterrows():
                term = str(row["termName"]).split("~")[-1]
                ax.text(
                    0.02,
                    index,
                    term,
                    transform=ax.get_yaxis_transform(),
                    va="center",
                    ha="left",
                    fontsize=9,
                )

            ax.set_xlabel("-log10(Benjamini-adjusted P-value)")
            ax.set_title(f"{title} GO Functional Enrichment")

            for spine in ax.spines.values():
                spine.set_linewidth(1.5)
            ax.tick_params(axis="both", width=1.5, length=4)

        fig.tight_layout()
        if save_path is not None:
            fig.savefig(save_path, dpi=300, bbox_inches="tight")
        return fig, ax

    # -----------------------------------------------------------------
    # 5. Community export
    # -----------------------------------------------------------------

    def save_communities(self, output_dir: str | os.PathLike) -> None:
        """Saves each community's induced network as a TSV edge list.

        Writes one ``community_<id>.txt`` file per detected community. Each
        file is a tab-separated edge list with a ``source`` / ``target``
        header followed by one row per edge in the community's induced
        subgraph.

        Args:
            output_dir: Directory to write community files into. Created if
                it does not exist.

        Raises:
            ValueError: If no communities have been built, or if the
                colocalization graph is unavailable.

        Examples:
            Export every community next to the analysis output::

                rdata.save_communities(output_dir="./community")
        """
        if not self.gene_colocation_community:
            raise ValueError(
                "No communities found. Run build_gene_colocation_communities() first."
            )
        if self.gene_colocation_graph is None:
            raise ValueError(
                "The colocalization graph is unavailable. Rebuild communities first."
            )
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        graph = self.gene_colocation_graph

        for community_id, genes in sorted(
            self.gene_colocation_community.items()
        ):
            subgraph = graph.subgraph(set(genes))
            output_file = output_dir / f"community_{community_id}.txt"

            with output_file.open(
                "w",
                newline="",
                encoding="utf-8",
            ) as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["source", "target"])
                for source, target in subgraph.edges():
                    writer.writerow([source, target])

        print(
            f"Saved {len(self.gene_colocation_community)} community networks "
            f"to {output_dir}."
        )

    # -----------------------------------------------------------------
    # 6. Subcellular-region enrichment
    # -----------------------------------------------------------------

    def community_enrich_region(
        self,
        gene_loc_file: str | os.PathLike,
        target_value: int | float = 1,
        alternative: str = "greater",
    ) -> dict[Any, dict[str, float]]:
        """Tests enrichment of each localization column in each community.

        For every non-metadata column in ``gene_loc_file``, treats genes whose
        value equals ``target_value`` as the target set, and tests whether
        each community is enriched for that set using
        ``location_enrichment``.

        Args:
            gene_loc_file: CSV path with a ``gene`` column and one or more
                localization columns. Metadata columns ``gene``, ``types``,
                ``count``, and ``evidence_source`` are ignored.
            target_value: Value in a localization column marking the target
                gene set.
            alternative: Alternative hypothesis passed to
                ``location_enrichment`` (e.g. ``"greater"``).

        Returns:
            Mapping ``community_id -> {region: p_value}``. Also stored on
            ``self.community_enrich_data``.

        Raises:
            ValueError: If no communities have been built, if
                ``gene_loc_file`` has no localization columns, or if it lacks
                a ``gene`` column.
        """
        if not self.gene_colocation_community:
            raise ValueError(
                "No communities found. Run build_gene_colocation_communities() first."
            )

        df = pd.read_csv(gene_loc_file, index_col=0)
        metadata_columns = {"gene", "types", "count", "evidence_source"}
        region_columns = [
            column for column in df.columns
            if column not in metadata_columns
        ]
        if not region_columns:
            raise ValueError("No localization columns were found in gene_loc_file.")
        if "gene" not in df.columns:
            raise ValueError("gene_loc_file must contain a 'gene' column.")

        enrichment_data: dict[Any, dict[str, float]] = {}

        for region in region_columns:
            target_mask = df[region].eq(target_value)
            target_genes = _as_gene_set(df.loc[target_mask, "gene"])

            result = location_enrichment(
                communities=self.gene_colocation_community,
                target_genes=target_genes,
                alternative=alternative,
            )
            if result.empty:
                continue

            for row in result.itertuples(index=False):
                enrichment_data.setdefault(row.community, {})[region] = (
                    row.p_value
                )
        sorted_enrichment = dict(
            sorted(enrichment_data.items(), key=lambda item: item[0])
        )

        self.community_enrich_data = sorted_enrichment
        return sorted_enrichment


    # -----------------------------------------------------------------
    # 7. Enrichment visualization
    # -----------------------------------------------------------------

    def draw_community_enrich(
        self,
        save_path: str | os.PathLike | None = None,
        figsize: tuple[float, float] = (5, 6),
        cmap: str = "Reds",
        *,
        ax=None,
        title: str | None = "Community Enrichment Heatmap",
        xlabel: str | None = "Enrichment term",
        ylabel: str | None = "Community",
        cbar: bool = True,
        cbar_label: str | None = "-log10(p-value)",
        title_kwargs: Mapping[str, Any] | None = None,
        label_kwargs: Mapping[str, Any] | None = None,
        tick_kwargs: Mapping[str, Any] | None = None,
        colorbar_tick_kwargs: Mapping[str, Any] | None = None,
        tight_layout: bool | None = None,
        dpi: int = 300,
        savefig_kwargs: Mapping[str, Any] | None = None,
        **heatmap_kwargs: Any,
    ):
        """Plots the community-by-localization enrichment p-value heatmap.

        The heatmap has communities on the y-axis and localization terms on the
        x-axis. Missing community/region combinations are filled with ``1.0``
        and p-values are clipped to ``[1e-300, 1.0]`` before ``-log10``
        transformation for display.

        Every visual aspect can be overridden: pass an existing ``ax`` to draw
        into your own layout, pass matplotlib/seaborn arguments through
        ``heatmap_kwargs`` or the ``*_kwargs`` dicts, and further customize the
        returned ``(fig, ax)`` afterwards.

        Args:
            save_path: Optional path; if given, the figure is saved at ``dpi``.
            figsize: Figure size in inches. Ignored when ``ax`` is provided.
            cmap: Matplotlib colormap name for the heatmap.
            ax: Existing axes to draw into. When given, no new figure is
                created and ``figsize`` is ignored. Defaults to ``None``.
            title: Axes title. Pass ``None`` or ``""`` to omit it.
            xlabel: X-axis label (localization terms). ``None`` omits it.
            ylabel: Y-axis label (communities). ``None`` omits it.
            cbar: Whether to draw the colorbar.
            cbar_label: Colorbar label. ``None`` keeps the seaborn default.
            title_kwargs: Matplotlib kwargs for the title, overriding the
                defaults ``{"fontsize": 14, "fontweight": "bold", "pad": 15}``.
            label_kwargs: Matplotlib kwargs for both axis labels, overriding
                the defaults ``{"fontsize": 12, "fontweight": "bold"}``.
            tick_kwargs: Matplotlib kwargs applied to both tick axes, e.g.
                ``{"labelsize": 7, "width": 1.0}``. Keys ``rotation``,
                ``labelsize``, ``width`` and ``length`` are accepted; the
                per-axis rotation defaults are 90 (x) and 0 (y).
            colorbar_tick_kwargs: Matplotlib kwargs for the colorbar ticks.
                Defaults to ``{"width": 1.5, "length": 5, "labelsize": 9}``.
            tight_layout: Whether to call ``fig.tight_layout()``. Defaults to
                ``True`` for a newly created figure and ``False`` when ``ax``
                is supplied, so an existing layout is never disturbed.
            dpi: Resolution used when saving.
            savefig_kwargs: Extra kwargs forwarded to ``fig.savefig()``,
                overriding the defaults ``{"dpi": dpi, "bbox_inches": "tight"}``.
            **heatmap_kwargs: Forwarded to :func:`seaborn.heatmap`, e.g.
                ``annot=True``, ``fmt=".2f"``, ``vmin``, ``vmax``,
                ``linewidths`` or ``cbar_kws``.

        Returns:
            A tuple ``(fig, ax)`` of the Matplotlib figure and axes.

        Raises:
            ValueError: If no enrichment results are available.

        Examples:
            Draw into a custom layout and restyle it::

                fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
                rdata.draw_community_enrich(ax=ax1, cmap="viridis", annot=True)
                rdata.draw_community_enrich(
                    ax=ax2,
                    title=None,
                    tick_kwargs={"labelsize": 6},
                    cmap="Blues",
                )
                fig.savefig("figure2c.pdf", bbox_inches="tight")
        """
        if not self.community_enrich_data:
            raise ValueError(
                "No enrichment results. Run community_enrich_region() first."
            )

        # community_enrich_data is {community: {region: p}}; orient the frame as
        # rows = communities, columns = regions so the axis labels below are true.
        heatmap_data = (
            pd.DataFrame(self.community_enrich_data)
            .T
            .fillna(1.0)
            .clip(lower=1e-300, upper=1.0)
        )
        plot_data = -np.log10(heatmap_data)

        created_figure = ax is None
        if created_figure:
            fig, ax = plt.subplots(figsize=figsize)
        else:
            fig = ax.figure

        # seaborn defaults, overridable by the caller's heatmap_kwargs.
        heatmap_args: dict[str, Any] = {
            "cmap": cmap,
            "cbar": cbar,
            "linewidths": 0.5,
            "linecolor": "white",
            "xticklabels": True,
            "yticklabels": True,
        }
        heatmap_args.update(heatmap_kwargs)

        cbar_kws = dict(heatmap_args.pop("cbar_kws", None) or {})
        if cbar and cbar_label is not None:
            cbar_kws.setdefault("label", cbar_label)
        if cbar:
            heatmap_args["cbar_kws"] = cbar_kws
        heatmap_args["ax"] = ax

        sns.heatmap(plot_data, **heatmap_args)

        # -------------------------------------------------------------
        # Text styling
        # -------------------------------------------------------------
        label_style: dict[str, Any] = {"fontsize": 12, "fontweight": "bold"}
        if label_kwargs:
            label_style.update(label_kwargs)

        if xlabel:
            ax.set_xlabel(xlabel, **label_style)
        if ylabel:
            ax.set_ylabel(ylabel, **label_style)

        if title:
            title_style: dict[str, Any] = {
                "fontsize": 14,
                "fontweight": "bold",
                "pad": 15,
            }
            if title_kwargs:
                title_style.update(title_kwargs)
            ax.set_title(title, **title_style)

        # -------------------------------------------------------------
        # Tick styling
        # -------------------------------------------------------------
        # Per-axis defaults; tick_kwargs wins over them.
        x_tick: dict[str, Any] = {"rotation": 90, "labelsize": 8, "width": 1.5, "length": 5}
        y_tick: dict[str, Any] = {"rotation": 0, "labelsize": 10, "width": 1.5, "length": 5}
        if tick_kwargs:
            x_tick.update(tick_kwargs)
            y_tick.update(tick_kwargs)

        ax.tick_params(axis="x", **x_tick)
        ax.tick_params(axis="y", **y_tick)

        # -------------------------------------------------------------
        # Colorbar styling (absent when cbar=False)
        # -------------------------------------------------------------
        if cbar and ax.collections:
            colorbar = getattr(ax.collections[0], "colorbar", None)
            if colorbar is not None:
                cbar_tick: dict[str, Any] = {
                    "width": 1.5,
                    "length": 5,
                    "labelsize": 9,
                }
                if colorbar_tick_kwargs:
                    cbar_tick.update(colorbar_tick_kwargs)
                colorbar.ax.tick_params(**cbar_tick)
                if cbar_label is not None:
                    colorbar.set_label(
                        cbar_label,
                        fontsize=label_style.get("fontsize", 10),
                        fontweight=label_style.get("fontweight", "bold"),
                    )

        if tight_layout is None:
            tight_layout = created_figure
        if tight_layout:
            fig.tight_layout()

        if save_path is not None:
            savefig_args: dict[str, Any] = {
                "dpi": dpi,
                "bbox_inches": "tight",
            }
            if savefig_kwargs:
                savefig_args.update(savefig_kwargs)
            fig.savefig(save_path, **savefig_args)

        return fig, ax

    # -----------------------------------------------------------------
    # 9. Cell-level localization score -> AnnData
    # -----------------------------------------------------------------

    def compute_cell_lscore(
        self,
        cell_ids: list[str] | str,
        points_elements: str,
        element_name: str,
        region: str,
        cell_col: str = "cell_id",
        gene_col: str = "feature_name",
        x_col: str = "x",
        y_col: str = "y",
        num_workers: int = 32,
    ) -> ad.AnnData:
        """Calculates cell-level gene localization scores as an AnnData.

        Extracts per-gene localization scores for the requested cells from a
        points element, assembles them into a sparse cell-by-gene matrix, and
        stores the result as an AnnData table. Genes are annotated with their
        mean score and a coarse ``cyto``/``nuc`` label based on a 0.5 cutoff.

        Args:
            cell_ids: A single cell ID or a list of cell IDs to include.
            points_elements: Key into ``self.points`` holding the transcript
                points element.
            element_name: Key under which the resulting AnnData is stored in
                ``self.tables``.
            region: Region label recorded in ``adata.obs["region"]``.
            cell_col: Column in the points element holding the cell ID.
            gene_col: Column in the points element holding the gene name.
            x_col: Column holding the x coordinate.
            y_col: Column holding the y coordinate.
            num_workers: Number of worker processes used to score cells.

        Returns:
            The constructed AnnData with ``obs`` (``region``, ``cell_id``),
            ``var`` (``mean``, ``location``, ``gene_ids``), and
            ``uns["spatialdata_attrs"]`` populated.

        Raises:
            ValueError: If ``cell_ids`` is empty after normalization.
            KeyError: If ``points_elements`` is not present in
                ``self.points``.

        Examples:
            Score the first ten cells and link the table to a shapes element::

                rdata.compute_cell_lscore(
                    cell_ids[:10],
                    points_elements="transcripts",
                    element_name="gene_loc",
                    region="cell_boundaries",
                )
        """
        if isinstance(cell_ids, str):
            cell_ids = [cell_ids]
        else:
            cell_ids = list(cell_ids)

        if not cell_ids:
            raise ValueError("cell_ids cannot be empty.")

        if points_elements not in self.points:
            raise KeyError(
                f"Points element {points_elements!r} was not found in self.points."
            )

        cell_points = self.points[points_elements]
        gene_lscore = compute_gene_location(
            cell_points,
            cell_ids,
            cell_col=cell_col,
            gene_col=gene_col,
            x_col=x_col,
            y_col=y_col,
            num_workers=num_workers,
        )

        # Clean up gene identifiers
        cleaned_scores: dict[str, dict[str, float]] = {}
        for cell_id, gene_values in gene_lscore.items():
            cleaned = {}
            for gene, value in gene_values.items():
                if gene is None or pd.isna(gene):
                    continue
                cleaned[str(gene)] = value
            cleaned_scores[cell_id] = cleaned

        output_cell_ids = list(cleaned_scores)
        gene_ids = sorted({
            gene
            for values in cleaned_scores.values()
            for gene in values
        })

        gene_to_index = {gene: i for i, gene in enumerate(gene_ids)}
        row_indices, column_indices, values = [], [], []

        for row_index, cell_id in enumerate(output_cell_ids):
            for gene, value in cleaned_scores[cell_id].items():
                if value is None or pd.isna(value):
                    continue
                row_indices.append(row_index)
                column_indices.append(gene_to_index[gene])
                values.append(float(value))

        score_matrix = csr_matrix(
            (values, (row_indices, column_indices)),
            shape=(len(output_cell_ids), len(gene_ids)),
            dtype=np.float32,
        )

        # ===== Key fix: leave the index unnamed and keep cell_id as a regular obs column =====
        adata = ad.AnnData(
            X=score_matrix,
            obs=pd.DataFrame(index=pd.Index(output_cell_ids)),  # do not set name="cell_id"
            var=pd.DataFrame(index=pd.Index(gene_ids, name="gene_id")),
        )

        adata.obs["cell_id"] = output_cell_ids  # regular column
        adata.obs["region"] = pd.Categorical([region] * adata.n_obs)

        mean_scores = np.asarray(score_matrix.mean(axis=0)).ravel()
        adata.var["mean"] = mean_scores
        adata.var["location"] = np.where(adata.var["mean"] > 0.5, "cyto", "nuc")
        adata.var["gene_ids"] = adata.var.index.astype(str)

        adata.uns["spatialdata_attrs"] = {
            "region": [region],
            "region_key": "region",
            "instance_key": "cell_id",  # points to the regular column
        }

        self.tables[element_name] = adata
        return adata



    def calculate_gene_line_enrichment(
        self,
        line: Any,
        gene_list: Iterable[str],
        buffer_distance: float = 0.5,
        gene_col: str = "feature_name",
        cell_col: str = "cell_id",
        x_col: str = "x",
        y_col: str = "y",
        points_element: str = "transcripts",
        n_permutations: int = 1000,
        random_seed: int = 42,
    ) -> pd.DataFrame:
        """Tests whether target genes are enriched near user-defined lines.

        Transcripts lying within ``buffer_distance`` of the supplied geometry
        form the observed set. Gene labels are then permuted within each cell
        to build a null distribution, and an empirical p-value is reported per
        target gene.

        Args:
            line: Geometry to measure against. Accepts a Shapely
                ``LineString``/``MultiLineString``/``Polygon``/
                ``MultiPolygon``/``GeometryCollection``, a GeoSeries or
                GeoDataFrame, an iterable of the above, or a sequence of
                ``(x, y)`` coordinates. Polygon boundaries are extracted
                automatically, and disconnected parts are merged without
                adding connecting segments.
            gene_list: Target genes to test.
            buffer_distance: Half-width of the corridor around the line, in
                the same units as the transcript coordinates. Must be
                positive.
            gene_col: Column containing transcript gene names.
            cell_col: Column identifying the cell each transcript belongs to.
                Permutations are performed independently within each cell.
            x_col: Column holding the x coordinate.
            y_col: Column holding the y coordinate.
            points_element: Key of the transcript points element in
                ``self.points``.
            n_permutations: Number of permutations used to build the null
                distribution. Must be at least 1.
            random_seed: Seed for the permutation RNG, for reproducibility.

        Returns:
            DataFrame with one row per target gene, reporting the observed
            count near the line, the expected count under permutation, the
            enrichment ratio, and the empirical p-value.

        Raises:
            ValueError: If ``buffer_distance`` is not positive, if
                ``n_permutations`` is below 1, if ``gene_list`` is empty, if
                no valid geometry is supplied, or if the transcript table has
                no usable records.
            KeyError: If a required transcript column is missing.
            TypeError: If ``line`` contains an unsupported geometry type.

        Examples:
            Test whether community 1 genes sit near the nuclear boundary::

                result = rdata.calculate_gene_line_enrichment(
                    line=rdata.shapes["nuc_boundaries"],
                    gene_list=gene_list,
                    buffer_distance=0.5,
                )
        """

        # ============================================================
        # 1. Validate parameters
        # ============================================================

        if buffer_distance <= 0:
            raise ValueError("buffer_distance must be greater than 0.")

        if n_permutations < 1:
            raise ValueError("n_permutations must be at least 1.")

        if not gene_list:
            raise ValueError("gene_list cannot be empty.")

        # ============================================================
        # 2. Convert input geometry into a unified line geometry
        # ============================================================

        def extract_line_parts(geometry):
            """
            Recursively extract line components from input geometries.

            Polygon and MultiPolygon are converted to their boundaries.
            Line geometries are retained directly.
            """

            if geometry is None or geometry.is_empty:
                return []

            # Repair invalid geometries when necessary.
            if not geometry.is_valid:
                geometry = shapely.make_valid(geometry)

            if isinstance(geometry, Polygon):
                return [geometry.boundary]

            elif isinstance(geometry, MultiPolygon):
                return [
                    polygon.boundary
                    for polygon in geometry.geoms
                    if not polygon.is_empty
                ]

            elif isinstance(geometry, (LineString, LinearRing)):
                return [geometry]

            elif isinstance(geometry, MultiLineString):
                return [geometry]

            elif isinstance(geometry, GeometryCollection):
                parts = []
                for geom in geometry.geoms:
                    parts.extend(extract_line_parts(geom))
                return parts

            else:
                raise TypeError(
                    f"Unsupported geometry type: {geometry.geom_type}. "
                    "Please provide line or polygon geometries."
                )

        def collect_geometries(geometry_input):
            """
            Collect geometries from Shapely objects, GeoSeries,
            GeoDataFrame, or iterable inputs.
            """

            # GeoDataFrame / GeoSeries
            if hasattr(geometry_input, "geometry"):
                geometries = geometry_input.geometry

            # A single Shapely geometry
            elif isinstance(
                    geometry_input,
                    (
                            Polygon,
                            MultiPolygon,
                            LineString,
                            MultiLineString,
                            LinearRing,
                            GeometryCollection,
                    ),
            ):
                geometries = [geometry_input]

            # Iterable of geometries
            else:
                geometries = list(geometry_input)

                # Also allow a simple coordinate sequence:
                # [(x1, y1), (x2, y2), ...]
                if (
                        len(geometries) >= 2
                        and isinstance(geometries[0], (tuple, list, np.ndarray))
                        and len(geometries[0]) >= 2
                        and np.isscalar(geometries[0][0])
                ):
                    geometries = [LineString(geometries)]

            return [
                geom for geom in geometries
                if geom is not None and not geom.is_empty
            ]

        geometries = collect_geometries(line)

        if not geometries:
            raise ValueError("No valid geometries were provided in line.")

        line_parts = []

        for geom in geometries:
            line_parts.extend(extract_line_parts(geom))

        if not line_parts:
            raise ValueError("No valid line components could be extracted.")

        # Merge disconnected line components.
        # This does not create artificial connecting segments.
        line_geometry = shapely.union_all(line_parts)

        # Buffer around all line components.
        line_buffer = line_geometry.buffer(buffer_distance)

        # ============================================================
        # 3. Load transcript data
        # ============================================================

        df = self.points[points_element]

        if hasattr(df, "compute"):
            df = df.compute()

        df = df.copy()

        required_cols = [gene_col, cell_col, x_col, y_col]

        missing_cols = [
            col for col in required_cols
            if col not in df.columns
        ]

        if missing_cols:
            raise KeyError(
                f"Missing columns in transcript data: {missing_cols}"
            )

        # Remove records with missing values in required columns.
        df = df.dropna(subset=required_cols).reset_index(drop=True)

        if df.empty:
            raise ValueError("No valid transcript records were found.")

        # Convert coordinates to numeric values.
        x = pd.to_numeric(df[x_col], errors="coerce").to_numpy()
        y = pd.to_numeric(df[y_col], errors="coerce").to_numpy()

        valid_coordinates = np.isfinite(x) & np.isfinite(y)

        df = df.loc[valid_coordinates].reset_index(drop=True)
        x = x[valid_coordinates]
        y = y[valid_coordinates]

        if df.empty:
            raise ValueError("No valid transcript coordinates were found.")

        # ============================================================
        # 4. Identify transcripts within the line buffer
        # ============================================================

        point_geometries = shapely.points(x, y)

        in_buffer = shapely.intersects(
            point_geometries,
            line_buffer,
        )

        n_line_transcripts = int(in_buffer.sum())

        if n_line_transcripts == 0:
            raise ValueError(
                "No transcripts were found within the specified line buffer."
            )

        genes = df[gene_col].to_numpy()
        cells = df[cell_col].to_numpy()

        local_genes = genes[in_buffer]

        # ============================================================
        # 5. Calculate observed gene proportions
        # ============================================================

        observed_counts = {
            gene: int(np.sum(local_genes == gene))
            for gene in gene_list
        }

        observed_ratios = {
            gene: observed_counts[gene] / n_line_transcripts
            for gene in gene_list
        }

        # ============================================================
        # 6. Prepare cell-wise permutation indices
        # ============================================================

        cell_indices = [
            group.index.to_numpy()
            for _, group in df.groupby(cell_col, sort=False)
        ]

        rng = np.random.default_rng(random_seed)

        # ============================================================
        # 7. Cell-wise permutation
        # ============================================================

        null_distributions = {
            gene: np.zeros(n_permutations, dtype=float)
            for gene in gene_list
        }

        for permutation_idx in range(n_permutations):

            shuffled_genes = genes.copy()

            # Randomly shuffle gene labels independently within each cell.
            for indices in cell_indices:
                shuffled_genes[indices] = rng.permutation(
                    shuffled_genes[indices]
                )

            # Only evaluate transcripts inside the line buffer.
            shuffled_local_genes = shuffled_genes[in_buffer]

            for gene in gene_list:
                null_distributions[gene][permutation_idx] = (
                        np.sum(shuffled_local_genes == gene)
                        / n_line_transcripts
                )

        # ============================================================
        # 8. Calculate enrichment statistics
        # ============================================================

        results = []

        for gene in gene_list:
            observed_ratio = observed_ratios[gene]
            null_values = null_distributions[gene]

            null_mean = float(np.mean(null_values))
            null_std = float(np.std(null_values, ddof=1)) if n_permutations > 1 else 0.0

            # One-sided empirical p-value:
            # Is the observed proportion greater than expected by chance?
            empirical_pvalue = (
                                       1 + np.sum(null_values >= observed_ratio)
                               ) / (n_permutations + 1)

            fold_enrichment = (
                observed_ratio / null_mean
                if null_mean > 0
                else np.nan
            )

            results.append({
                "gene": gene,
                "n_line_transcripts": n_line_transcripts,
                "n_observed": observed_counts[gene],
                "observed_ratio": observed_ratio,
                "null_mean": null_mean,
                "null_std": null_std,
                "fold_enrichment": fold_enrichment,
                "empirical_pvalue": empirical_pvalue,
            })

        result = pd.DataFrame(results)

        # ============================================================
        # 9. Benjamini-Hochberg FDR correction
        # ============================================================

        pvalues = result["empirical_pvalue"].to_numpy()

        n_tests = len(pvalues)
        order = np.argsort(pvalues)

        ranked_pvalues = pvalues[order]

        adjusted = ranked_pvalues * n_tests / np.arange(1, n_tests + 1)

        # Enforce monotonicity.
        adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]

        fdr = np.empty(n_tests, dtype=float)
        fdr[order] = np.minimum(adjusted, 1.0)

        result["fdr"] = fdr

        return result
