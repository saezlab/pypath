"""Audit two candidate networks from the pypath monorepo client (Python >=3.11).

In a fresh environment:
pip install 'omnipath-client @ git+https://github.com/saezlab/pypath.git@d8e7329d960205875b93bc1e818731aa53d049cf#subdirectory=packages/query/python'
python omnipath_scope_audit.py ./example --sample
python omnipath_scope_audit.py ./catalog

Use a new directory per run. Default installs the union of two catalog tags.
These are candidate scopes, not proof of drug status or transcriptional activity.
Review resources and predicates before interpreting edges. All taxa are included.
"""

import argparse
from pathlib import Path

import omnipath_client as op

RELEASE = "2026.10.25.1"
SAMPLE = set(
    "abs cancerdrugsdb collectri dgidb drugcentral encode guidetopharma "
    "htri oreganno pazar trrust".split()
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--sample", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    data = args.out / "data"
    scopes = []
    for r in op.available(release=RELEASE):
        name = r["resource_id"]
        if args.sample and name not in SAMPLE:
            continue
        for tag in r["tags"]:
            if tag["id"] in ("compound_target_interactions", "gene_regulation"):
                scopes.append((name, tag["id"]))
    names = sorted({name for name, _ in scopes})
    if not names or (args.sample and set(names) != SAMPLE):
        raise RuntimeError("Unexpected release catalog")
    op.init(names, data_dir=data, release=RELEASE, progress=print)
    with op.connect(data_dir=data) as db:
        export(db.connection, scopes, args.out)


def export(c, scopes, out):
    c.execute("create temp table tags(resource varchar, scope varchar)")
    c.executemany("insert into tags values (?, ?)", scopes)
    # Keep one row per statement per scope. The role assignment never changes
    # subject/object, direction, sign, qualifiers or evidence of the original.
    c.execute("""
    create temp table candidates as
    with tagged as (
      select relation_n, scope, list(distinct resource order by resource) matched_resources
      from relation r, unnest(r.resources) u(resource) join tags using(resource)
      where r.predicate in ('affects','regulates','interacts_with',
          'directly_physically_interacts_with','associated_with')
      group by 1,2
    ), roles as (
      select t.*, r.subject_n, r.object_n,
        case when scope='compound_target_interactions' then
          case when s.chemical and o.entity_type in ('gene','protein','protein_family','macromolecular_complex') then true
               when o.chemical and s.entity_type in ('gene','protein','protein_family','macromolecular_complex') then false end
        else
          case when s.entity_type in ('protein','macromolecular_complex') and o.entity_type in ('gene','regulatory_region') then true
               when o.entity_type in ('protein','macromolecular_complex') and s.entity_type in ('gene','regulatory_region') then false end
        end as role_first
      from tagged t join relation r using(relation_n)
      join entity s on s.entity_n=r.subject_n join entity o on o.entity_n=r.object_n
    )
    select * from roles where role_first is not null;

    create temp table members as
    with endpoints as (
      select subject_n entity_n from candidates union select object_n from candidates
    ), keyed as (
      select e.*,
        case when chemical and namespace='inchikey'
               and regexp_full_match(identifier,'[A-Z]{14}-[A-Z]{10}-[A-Z]')
             then 'inchikey:' || identifier
             when not chemical and entity_type in ('protein','gene')
               and regexp_full_match(gene_group,'entrez:[1-9][0-9]*')
               and gene_reference_keys=[gene_group] then gene_group end proposed
      from endpoints join entity e using(entity_n)
    ), conflicts as (
      select proposed from keyed where starts_with(proposed,'entrez:')
      group by proposed having count(distinct nullif(taxon,''))>1
    )
    select k.*,
      case when x.proposed is not null then 'multiple_taxa'
           when k.proposed is not null then 'mapped'
           when chemical then 'no_canonical_full_inchikey'
           when entity_type not in ('protein','gene') then 'unsupported_type'
           when len(gene_reference_keys)>1 then 'multiple_gene_references'
           else 'no_consensus_gene' end as mapping_status,
      case when x.proposed is null then k.proposed end node_id
    from keyed k left join conflicts x using(proposed);

    create temp table audit as
    select t.scope,t.matched_resources,t.role_first,r.*,
      s.node_id subject_id,o.node_id object_id,
      s.mapping_status subject_status,o.mapping_status object_status,
      if(t.role_first,s.node_id,o.node_id) as compound_or_tf,
      if(t.role_first,o.node_id,s.node_id) as target_or_locus
    from candidates t join relation r using(relation_n)
    join members s on s.entity_n=r.subject_n join members o on o.entity_n=r.object_n;
    create temp view edges as select * from audit where subject_id is not null and object_id is not null;
    create temp view nodes as
      select node_id,list(distinct entity_n order by entity_n) member_ids,
             list(distinct label order by label) labels
      from members where node_id in (select subject_id from edges union select object_id from edges)
      group by node_id;
    """)
    assert (
        c.sql("select count(*) from candidates").fetchone()
        == c.sql("select count(distinct (scope,relation_key)) from audit").fetchone()
    )
    queries = {
        "resources": "select * from resources join tags on resource_id=resource",
        "release_info": "select * exclude(data_dir) from database_info",
        "nodes": "from nodes",
        "members": "from members",
        "edges": "from edges",
        "unmapped": "from audit where subject_id is null or object_id is null",
        "counts": """select scope,subject_status,object_status,count(*) as statements
                     from audit group by all order by 1,4 desc""",
    }
    for table in ("entity_identifier", "entity_annotation", "entity_evidence"):
        queries[table] = f"from {table} semi join members using(entity_n)"
    for table in ("relation_annotation", "relation_evidence"):
        queries[table] = f"from {table} semi join audit using(relation_n)"
    for name, query in queries.items():
        c.sql(query).write_parquet(str(out / f"{name}.parquet"))
    c.sql("""select scope,count(*) candidates,count(target_or_locus) filter
             (where compound_or_tf is not null) mapped,
             count(distinct (compound_or_tf,target_or_locus)) filter
             (where compound_or_tf is not null and target_or_locus is not null) pairs
             from audit group by scope""").show()


if __name__ == "__main__":
    main()
