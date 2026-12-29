\pset pager off
\pset border 0
set statement_timeout = '280s';

create temp table en_items as
select itemid from mimiciii.d_items
where linksto = 'inputevents_cv'
  and (label ilike '%ensure%' or label ilike '%enfamil%' or label ilike '%similac%'
       or label ilike '%neocate%' or label ilike '%elecare%' or label ilike '%prosobee%'
       or label ilike '%pregestimil%' or label ilike '%nutramigen%' or label ilike '%alimentum%'
       or label ilike '%pediasure%' or label ilike '%boost%' or label ilike '%isocal%'
       or label ilike '%osmolite%' or label ilike '%jevity%' or label ilike '%nepro%'
       or label ilike '%peptamen%' or label ilike '%vivonex%' or label ilike '%tolerex%'
       or label ilike '%breast milk%' or label ilike '%human milk%' or label ilike '%EBM%'
       or label ilike '%fortifier%' or label ilike '%formula%' or label ilike '%milk%');

create temp table pnitem as
select itemid from mimiciii.d_items
where linksto='inputevents_cv'
  and (label ilike '%TPN%' or label ilike '%lipid%' or label ilike '%amino acid%'
       or label ilike '%parenteral%' or label ilike '%travasol%' or label ilike '%intralipid%');

create temp table pn as
select icustay_id, min(charttime) as first_pn, count(distinct date(charttime)) as pn_days
from mimiciii.inputevents_cv where itemid in (select itemid from pnitem) group by 1;

create temp table db as
select hadm_id, max(valuenum) as dbil from mimiciii.labevents
where itemid = 50883 and valuenum is not null group by 1;

create temp table coh as
select i.icustay_id, i.hadm_id, pn.first_pn, pn.pn_days,
       extract(epoch from (pn.first_pn - p.dob))/86400.0 as age_d,
       case when extract(epoch from (pn.first_pn - p.dob))/86400.0 > 3 then 1 else 0 end as delay,
       db.dbil,
       case when pn.pn_days >= 14 and db.dbil > 2 then 1 else 0 end as pnac
from mimiciii.icustays i
join pn on pn.icustay_id = i.icustay_id
join mimiciii.patients p on p.subject_id = i.subject_id
left join db on db.hadm_id = i.hadm_id
where i.first_careunit = 'NICU'
  and extract(epoch from (pn.first_pn - p.dob))/86400.0 between -1 and 400
  and db.dbil is not null;

\echo '=== A. EN volume in the 3 days BEFORE PN start, by delay group ==='
with en_pre as (
  select c.icustay_id, sum(c.amount) as en_ml, count(*) as n_rec
  from mimiciii.inputevents_cv c
  join coh on coh.icustay_id = c.icustay_id
  where c.itemid in (select itemid from en_items)
    and c.charttime between coh.first_pn - interval '3 days' and coh.first_pn
  group by 1
)
select coh.delay,
       count(*) as n,
       count(*) filter (where en_pre.icustay_id is not null) as any_en_pre,
       round(100.0*count(*) filter (where en_pre.icustay_id is not null)/count(*),1) as pct_any_en,
       round(avg(en_pre.en_ml)::numeric,1) as mean_ml,
       round((percentile_cont(0.5) within group (order by en_pre.en_ml))::numeric,1) as med_ml
from coh left join en_pre on en_pre.icustay_id = coh.icustay_id
group by 1 order by 1 desc;

\echo '=== B. PNAC by whether EN had started before PN ==='
with en_pre as (
  select distinct c.icustay_id
  from mimiciii.inputevents_cv c join coh on coh.icustay_id = c.icustay_id
  where c.itemid in (select itemid from en_items)
    and c.charttime between coh.first_pn - interval '3 days' and coh.first_pn
)
select case when en_pre.icustay_id is not null then 'EN started before PN' else 'No EN before PN' end as grp,
       count(*) as n,
       sum(coh.pnac) as pnac,
       round(100.0*sum(coh.pnac)/count(*),1) as pct
from coh left join en_pre on en_pre.icustay_id = coh.icustay_id
group by 1 order by 1;
