\pset pager off
\pset border 0
set statement_timeout = '280s';

create temp table en_items as
select itemid, label from mimiciii.d_items
where linksto = 'inputevents_cv'
  and (label ilike '%ensure%' or label ilike '%enfamil%' or label ilike '%similac%'
       or label ilike '%neocate%' or label ilike '%elecare%' or label ilike '%prosobee%'
       or label ilike '%pregestimil%' or label ilike '%nutramigen%' or label ilike '%alimentum%'
       or label ilike '%pediasure%' or label ilike '%boost%' or label ilike '%isocal%'
       or label ilike '%osmolite%' or label ilike '%jevity%' or label ilike '%nepro%'
       or label ilike '%peptamen%' or label ilike '%vivonex%' or label ilike '%tolerex%'
       or label ilike '%breast milk%' or label ilike '%human milk%' or label ilike '%EBM%'
       or label ilike '%fortifier%' or label ilike '%formula%' or label ilike '%milk%');

\echo '=== EN item count ==='
select count(*) as en_items from en_items;

create temp table pnitem as
select itemid from mimiciii.d_items
where linksto='inputevents_cv'
  and (label ilike '%TPN%' or label ilike '%lipid%' or label ilike '%amino acid%'
       or label ilike '%parenteral%' or label ilike '%travasol%' or label ilike '%intralipid%');

create temp table pn as
select icustay_id, min(charttime) as first_pn, count(distinct date(charttime)) as d
from mimiciii.inputevents_cv where itemid in (select itemid from pnitem) group by 1;

\echo '=== EN coverage among NICU PN patients ==='
with nicu_pn as (
  select i.icustay_id from mimiciii.icustays i join pn on pn.icustay_id=i.icustay_id
  where i.first_careunit='NICU'
),
en as (
  select distinct icustay_id from mimiciii.inputevents_cv
  where itemid in (select itemid from en_items)
)
select count(*) as pn_stays,
       count(*) filter (where en.icustay_id is not null) as with_any_en,
       round(100.0*count(*) filter (where en.icustay_id is not null)/count(*),1) as pct
from nicu_pn left join en on en.icustay_id = nicu_pn.icustay_id;

\echo '=== EN within +/- 2 d of PN start ==='
with nicu_pn as (
  select i.icustay_id, pn.first_pn from mimiciii.icustays i join pn on pn.icustay_id=i.icustay_id
  where i.first_careunit='NICU'
),
en_near as (
  select distinct n.icustay_id
  from nicu_pn n
  join mimiciii.inputevents_cv c on c.icustay_id = n.icustay_id
  where c.itemid in (select itemid from en_items)
    and abs(extract(epoch from (c.charttime - n.first_pn)))/86400.0 <= 2
)
select count(*) as pn_stays,
       count(*) filter (where e.icustay_id is not null) as en_within_2d,
       round(100.0*count(*) filter (where e.icustay_id is not null)/count(*),1) as pct
from nicu_pn left join en_near e on e.icustay_id = nicu_pn.icustay_id;
