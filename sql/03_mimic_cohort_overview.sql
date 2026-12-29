\pset pager off
\pset border 0
set statement_timeout = '280s';

with pnitem as (
  select itemid from mimiciii.d_items
  where linksto='inputevents_cv'
    and (label ilike '%TPN%' or label ilike '%lipid%' or label ilike '%amino acid%'
         or label ilike '%parenteral%' or label ilike '%travasol%' or label ilike '%intralipid%')
),
pn as (
  select icustay_id, count(distinct date(charttime)) d
  from mimiciii.inputevents_cv where itemid in (select itemid from pnitem) group by 1
),
feed as (
  select icustay_id, count(*) n, max(valuenum) maxfeed
  from mimiciii.chartevents where itemid = 3663 and valuenum is not null group by 1
),
db as (
  select hadm_id, max(valuenum) mx from mimiciii.labevents
  where itemid = 50883 and valuenum is not null group by 1
)
select
  count(*) as pn_stays,
  count(*) filter (where f.icustay_id is not null) as with_feed,
  count(*) filter (where db.mx is not null) as with_dbil,
  count(*) filter (where f.icustay_id is not null and db.mx is not null) as with_both,
  count(*) filter (where pn.d >= 14) as pn_ge14,
  count(*) filter (where pn.d >= 14 and db.mx > 2) as pnac,
  count(*) filter (where pn.d >= 14 and db.mx > 2 and f.icustay_id is not null) as pnac_with_feed
from mimiciii.icustays i
join pn on pn.icustay_id = i.icustay_id
left join feed f on f.icustay_id = i.icustay_id
left join db on db.hadm_id = i.hadm_id
where i.first_careunit = 'NICU';
