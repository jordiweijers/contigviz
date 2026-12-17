import argparse
import csv
import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from matplotlib import colormaps

from contigviz import (
    Category, CategoryRule, ContigID, Database, FamilyID, PartialContigID,
    assign_category, fetch_contig, plot_contigs,
)
from contigviz.cli.common import setup_logging
from contigviz.schemas import SCHEMAS, DatabaseSchema


logger = logging.getLogger(__name__)

# One color per searched family: tab20 without its two oranges, which look like the default color of plot_contigs.
FAMILY_COLORS = [color for i, color in enumerate(colormaps["tab20"].colors) if i not in (2, 3)]
# Stands in the family order for a feature without a protein family.
NO_FAMILY = "-"


def parse_arguments():
    parser = argparse.ArgumentParser(description="Find the loci where features of the given protein families lie next to each other, group them by the order of the protein families in and around them and plot one example of each order")
    parser.add_argument(
        "-d", "--database", type=str, required=True, choices=sorted(SCHEMAS), help="Name of the database to search"
    )
    parser.add_argument(
        "--families", type=str, nargs="+", required=True, help="IDs of the protein families to search for (space-separated)"
    )
    parser.add_argument(
        "--max-gap", type=int, default=0,
        help="Number of other features allowed between two features of the families in one locus (default: 0, directly next to each other)"
    )
    parser.add_argument(
        "--min-families", type=int,
        help="Number of different families a locus must contain (default: all of --families)"
    )
    parser.add_argument(
        "--flank", type=int, default=2, help="Number of features to include on each side of a locus (default: 2)"
    )
    parser.add_argument(
        "-o", "--output_file", type=Path, required=True,
        help="Output file path for the plot; the extension sets the format (e.g. tra.svg or tra.png). A table of all loci <name>.tsv and a log file <name>.log are written next to it"
    )
    args = parser.parse_args()
    args.families = list(dict.fromkeys(args.families))
    if args.min_families is None:
        args.min_families = len(args.families)
    if not 1 <= args.min_families <= len(args.families):
        parser.error(f"argument --min-families: must be between 1 and the number of --families ({len(args.families)}), not {args.min_families}")
    for flag, value in (("--max-gap", args.max_gap), ("--flank", args.flank)):
        if value < 0:
            parser.error(f"argument {flag}: must be 0 or more, not {value}")
    return args


def locus_query(schema: DatabaseSchema, n_families: int) -> str:
    """
    Build the query that finds the loci where features of the given families lie next to each other, and returns each locus with its flanks, one row per feature. Features are numbered by their start on each contig, over all feature tables, so a pseudogene counts as a feature too. Only the contigs with enough of the families are numbered.
    The query has named parameters: family_0, family_1, ... for the family IDs, min_families, max_gap and flank.
    Args:
        schema (DatabaseSchema): The schema of the database to search.
        n_families (int): The number of family IDs that will be passed.
    Returns:
        str: The query, with the columns contig, locus (the number of its first feature of the families), pos, start, end, family and length (of the contig).
    """
    in_families = f"IN ({', '.join(f'%(family_{i})s' for i in range(n_families))})"
    family_hits = "\n            UNION ALL\n            ".join(
        f"SELECT f.{source.contig_column} AS contig, m.{source.mcl_family_column} AS family FROM {source.mcl_table} m "
        f"JOIN {source.table} f ON f.{source.id_column} = m.{source.mcl_id_column} "
        f"WHERE m.{source.mcl_family_column} {in_families}"
        for source in schema.features
    )
    features = "\n            UNION ALL\n            ".join(
        f"SELECT f.{source.contig_column} AS contig, f.{source.start_column} AS start, f.{source.end_column} AS `end`, m.{source.mcl_family_column} AS family "
        f"FROM {source.table} f LEFT JOIN {source.mcl_table} m ON m.{source.mcl_id_column} = f.{source.id_column} "
        f"WHERE f.{source.contig_column} IN (SELECT contig FROM hit_contigs)"
        for source in schema.features
    )
    contigs = schema.contigs
    return f"""
        WITH family_hits AS (
            {family_hits}
        ),
        -- First let's filter out all the contigs that do not have enough of the families to form a locus at all.
        hit_contigs AS (
            SELECT contig FROM family_hits GROUP BY contig HAVING COUNT(DISTINCT family) >= %(min_families)s
        ),
        -- Then lets get all the features from those contigs
        features AS (
            {features}
        ),
        -- To have a consistent ordering a position is assigned to each feature based on their start and end coordinates.
        ranked AS (
            SELECT contig, start, `end`, family, ROW_NUMBER() OVER (PARTITION BY contig ORDER BY start, `end`) AS pos FROM features
        ),
        -- Then hits are created for the features of the families, each with its own position and the position of the previous hit one on the contig as well. 
        hits AS (
            SELECT contig, pos, family, LAG(pos) OVER (PARTITION BY contig ORDER BY pos) AS previous
            FROM ranked WHERE family {in_families}
        ),
        -- A new run is created either at the first hit of a contig or whenever the gap to the previous hit exceeds max_gap.
        runs AS (
            SELECT contig, pos, family, SUM(previous IS NULL OR pos - previous - 1 > %(max_gap)s) OVER (PARTITION BY contig ORDER BY pos) AS run
            FROM hits
        ),
        -- Finally runs that have enough different families are considered loci.
        loci AS (
            SELECT contig, MIN(pos) AS first, MAX(pos) AS last FROM runs GROUP BY contig, run HAVING COUNT(DISTINCT family) >= %(min_families)s
        )
        SELECT l.contig, l.first AS locus, r.pos, r.start, r.`end`, r.family, c.{contigs.length_column} AS length
        FROM loci l
        JOIN ranked r ON r.contig = l.contig AND r.pos BETWEEN l.first - %(flank)s AND l.last + %(flank)s
        JOIN {contigs.table} c ON c.{contigs.id_column} = l.contig
        ORDER BY l.contig, l.first, r.pos
    """


def find_loci(database: Database, families: List[FamilyID], max_gap: int, min_families: int, flank: int) -> Dict[PartialContigID, Tuple[Optional[FamilyID], ...]]:
    """
    Find the loci where features of the given families lie next to each other, with their flanks. Loci with a feature that wraps around the origin are skipped, because slices across the origin are not supported yet.
    Args:
        database (Database): The database to search.
        families (List[FamilyID]): The protein families to search for.
        max_gap (int): The number of other features allowed between two features of the families in one locus.
        min_families (int): The number of different families a locus must contain.
        flank (int): The number of features to include on each side of a locus.
    Returns:
        Dict[PartialContigID, Tuple[Optional[FamilyID], ...]]: The loci with their flanks, ordered by contig and position, each with the protein families of its features in order; None for a feature without a protein family.
    """
    family_ids = tuple(family.source_id for family in families)
    params = {
        "min_families": min_families,
        "max_gap": max_gap,
        "flank": flank,
        **{f"family_{i}": family_id for i, family_id in enumerate(family_ids)},
    }
    rows = database.query(locus_query(database.schema, len(families)), params)
    windows: Dict[Tuple, List[dict]] = {}
    for row in rows:
        windows.setdefault((row["contig"], row["locus"]), []).append(row)

    loci, skipped = {}, 0
    for (contig_id, _), window in windows.items():
        # Some databases store a wrapping feature with start > end, others, e.g. ESKAPEE25, as running past the end of the contig.
        if any(row["start"] > row["end"] or row["end"] > row["length"] for row in window):
            skipped += 1
            continue
        locus_id = PartialContigID(
            source_id=str(contig_id),
            start=min(int(row["start"]) for row in window),
            end=max(int(row["end"]) for row in window),
        )
        loci[locus_id] = tuple(FamilyID(str(row["family"])) if row["family"] is not None else None for row in window)
    logger.info(
        f"Found {len(windows)} loci with at least {min_families} of the families {', '.join(family_ids)} (at most {max_gap} other features apart) "
        f"on {len({contig_id for contig_id, _ in windows})} contigs"
    )
    if skipped:
        logger.warning(f"Skipped {skipped} loci with a feature that wraps around the origin, because slices across the origin are not supported yet")
    return loci


def family_order(families: Tuple[Optional[FamilyID], ...]) -> Tuple[str, ...]:
    """
    Write the protein families of a locus as text, with NO_FAMILY for a feature without one.
    """
    return tuple(family.source_id if family is not None else NO_FAMILY for family in families)


def group_by_family_order(loci: Dict[PartialContigID, Tuple[Optional[FamilyID], ...]]) -> List[List[PartialContigID]]:
    """
    Group loci with the same order of protein families. A reversed order counts as the same, as it is the same arrangement on the other strand.
    Args:
        loci (Dict[PartialContigID, Tuple[Optional[FamilyID], ...]]): The loci with their protein families, as returned by find_loci.
    Returns:
        List[List[PartialContigID]]: The groups, from the most loci to the fewest; groups of the same size keep the order in which they first appear.
    """
    groups: Dict[Tuple[str, ...], List[PartialContigID]] = {}
    for locus_id, families in loci.items():
        order = family_order(families)
        groups.setdefault(min(order, order[::-1]), []).append(locus_id)
    return sorted(groups.values(), key=len, reverse=True)


def write_loci_table(path: Path, arrangements: List[List[PartialContigID]], loci: Dict[PartialContigID, Tuple[Optional[FamilyID], ...]]) -> None:
    """
    Write every locus to a tab-separated file, with the number of its arrangement as in the plot.
    Args:
        path (Path): The file to write.
        arrangements (List[List[PartialContigID]]): The loci, grouped by family order, as returned by group_by_family_order.
        loci (Dict[PartialContigID, Tuple[Optional[FamilyID], ...]]): The protein families of each locus, as returned by find_loci.
    """
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["arrangement", "contig", "start", "end", "families"])
        for number, locus_ids in enumerate(arrangements, start=1):
            for locus_id in locus_ids:
                writer.writerow([number, locus_id.source_id, locus_id.start, locus_id.end, ",".join(family_order(loci[locus_id]))])


def main():
    # ---------- Parse command line arguments and setup logging ----------
    args = parse_arguments()
    args.output_file.parent.mkdir(parents=True, exist_ok=True)
    setup_logging(args.output_file.with_suffix(".log"))
    families = [FamilyID(family) for family in args.families]
    if len(families) > len(FAMILY_COLORS):
        logger.warning(f"{len(families)} families but only {len(FAMILY_COLORS)} colors, so some families share a color")

    # ---------- Find the loci and load one example contig per family order ----------
    with Database(SCHEMAS[args.database]) as database:
        loci = find_loci(database, families, args.max_gap, args.min_families, args.flank)
        if not loci:
            logger.warning("No loci found, so there is nothing to plot")
            return
        arrangements = group_by_family_order(loci)
        examples = [locus_ids[0] for locus_ids in arrangements]
        # A contig with loci in several family orders is loaded once.
        contigs = {
            source_id: fetch_contig(database, ContigID(source_id))
            for source_id in dict.fromkeys(locus_id.source_id for locus_id in examples)
        }
    logger.info(f"Grouped the loci into {len(arrangements)} family orders")

    # ---------- Assign a category to each family and cut out the examples ----------
    for i, family in enumerate(families):
        rule = CategoryRule(Category(f"Family {family.source_id}", FAMILY_COLORS[i % len(FAMILY_COLORS)]), {family})
        assign_category(contigs.values(), rule)
    slices = []
    for locus_id, locus_ids in zip(examples, arrangements):
        contig = contigs[locus_id.source_id]
        contig.label = f"Contig {locus_id.source_id}: {len(locus_ids)} {'locus' if len(locus_ids) == 1 else 'loci'}"
        slices.append(contig.slice(locus_id.start, locus_id.end))

    # ---------- Write the table and plot the examples ----------
    table_file = args.output_file.with_suffix(".tsv")
    write_loci_table(table_file, arrangements, loci)
    logger.info(f"Saved all loci to {table_file}")
    plot_contigs(slices, args.output_file)
    logger.info(f"Saved plot to {args.output_file}")


if __name__ == "__main__":
    main()
