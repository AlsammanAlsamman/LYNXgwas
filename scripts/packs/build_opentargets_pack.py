"""Build the offline Open Targets pack (one pinned Platform release) that replaces the live GraphQL calls of
OpenTargetsL2GClient.

Input: <release dir> with credible_set/, l2g_prediction/, enhancer_to_gene/, target/ Parquet files
(scripts/packs/fetch_opentargets.py). Output (GRCh38, tab-separated, gzip; indexed afterwards with
`java GnomadAf index` / `java GnomadAf index-bed`):

  ot_l2g_<release>.tsv.gz   chr pos ref alt n_credible_sets genes
      one row per variant that lies in at least one GWAS credible set with locus-to-gene predictions;
      genes = symbol:best L2G score:number of those credible sets, ';'-separated, best first (top 15)
  ot_e2g_<release>.tsv.gz   chr start end gene score biosample distance_to_tss pmid
      the enhancer-to-gene intervals (ENCODE-rE2G) as published, 0-based starts

Same content as the API answers the client used (credible sets containing the variant, their L2G genes; the
enhancer intervals containing the variant), except that only GWAS credible sets with L2G are counted.

    python -I scripts/packs/build_opentargets_pack.py <release dir> <out dir> [release]
"""
import os
import sys
import time

import duckdb


def main(src, out, release="26.09"):
    os.makedirs(out, exist_ok=True)
    c = duckdb.connect()
    c.sql("SET preserve_insertion_order = false")
    c.sql("SET memory_limit = '6GB'")                       # the rest spills to disk
    c.sql(f"SET temp_directory = '{os.path.join(out, 'duckdb_tmp').replace(chr(92), '/')}'")
    t0 = time.time()
    p = lambda d: os.path.join(src, d, "*.parquet").replace("\\", "/")
    c.sql(f"create table sym as select id, approvedSymbol as symbol from read_parquet('{p('target')}')")
    c.sql(f"create table l2g as select studyLocusId, geneId, score from read_parquet('{p('l2g_prediction')}')")
    c.sql("create table sets as select distinct studyLocusId from l2g")
    c.sql(f"""create table member as
              select distinct cs.studyLocusId, u.v.variantId as variantId
              from read_parquet('{p('credible_set')}') cs
              join sets using (studyLocusId), unnest(cs.locus) as u(v)""")
    print("variant-set pairs:", c.sql("select count(*) from member").fetchall()[0][0], f"({time.time() - t0:.0f} s)", flush=True)
    l2g_out = os.path.join(out, f"ot_l2g_{release}.tsv.gz").replace("\\", "/")
    c.sql(f"""copy (
        with g as (
            select m.variantId, coalesce(s.symbol, l.geneId) as gene, max(l.score) as best, count(distinct l.studyLocusId) as n
            from member m join l2g l using (studyLocusId) left join sym s on s.id = l.geneId
            group by 1, 2),
        r as (
            select variantId, string_agg(gene || ':' || round(best, 3) || ':' || n, ';' order by best desc) filter (where rk <= 15) as genes
            from (select *, row_number() over (partition by variantId order by best desc) as rk from g)
            group by 1),
        n as (select variantId, count(*) as n_cs from member group by 1)
        select split_part(variantId, '_', 1) as chr, cast(split_part(variantId, '_', 2) as integer) as pos,
               split_part(variantId, '_', 3) as ref, split_part(variantId, '_', 4) as alt, n.n_cs as n_credible_sets, r.genes
        from n join r using (variantId)
        where regexp_matches(variantId, '^([0-9]+|X|Y)_[0-9]+_[ACGT]+_[ACGT]+$')   -- main chromosomes only (no alt contigs)
        order by chr, pos
    ) to '{l2g_out}' (format csv, delimiter '\t', header true, compression gzip)""")
    print("wrote", l2g_out, f"({time.time() - t0:.0f} s)", flush=True)
    e2g_out = os.path.join(out, f"ot_e2g_{release}.tsv.gz").replace("\\", "/")
    c.sql(f"""copy (
        select e.chromosome as chr, e."start" as "start", e."end" as "end", coalesce(s.symbol, e.geneId) as gene,
               round(e.score, 4) as score, replace(coalesce(e.biosampleName, e.biosampleId), chr(9), ' ') as biosample,
               e.distanceToTss as distance_to_tss, coalesce(e.pmid, '') as pmid
        from read_parquet('{p('enhancer_to_gene')}') e left join sym s on s.id = e.geneId
        where regexp_matches(e.chromosome, '^([0-9]+|X|Y)$')
        order by chr, "start"
    ) to '{e2g_out}' (format csv, delimiter '\t', header true, compression gzip)""")
    print("wrote", e2g_out, f"({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:4])
