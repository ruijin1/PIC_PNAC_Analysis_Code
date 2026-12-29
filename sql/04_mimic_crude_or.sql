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
  select icustay_id, min(charttime) as first_pn, count(distinct date(charttime)) as d
  from mimiciii.inputevents_cv where itemid in (select itemid from pnitem) group by 1
),
db as (
  select hadm_id, max(valuenum) mx from mimiciii.labevents
  where itemid = 50883 and valuenum is not null group by 1
),
feed as (
  select icustay_id, avg(valuenum) meanfeed from mimiciii.chartevents
  where itemid = 3663 and valuenum is not null group by 1
),
coh as (
  select i.icustay_id, i.hadm_id,
         extract(epoch from (pn.first_pn - p.dob))/86400.0 as age_d,
         pn.d as pn_days,
         db.mx as dbil,
         f.meanfeed,
         case when pn.d >= 14 and db.mx > 2 then 1 else 0 end as pnac,
         case when extract(epoch from (pn.first_pn - p.dob))/86400.0 > 3 then 1 else 0 end as delay
  from mimiciii.icustays i
  join pn on pn.icustay_id = i.icustay_id
  join mimiciii.patients p on p.subject_id = i.subject_id
  left join db on db.hadm_id = i.hadm_id
  left join feed f on f.icustay_id = i.icustay_id
  where i.first_careunit = 'NICU' and db.mx is not null
    and extract(epoch from (pn.first_pn - p.dob))/86400.0 between -1 and 400
)
select
  count(*) as n,
  sum(case when delay=1 and pnac=1 then 1 else 0 end) as a_delay_pnac,
  sum(case when delay=1 and pnac=0 then 1 else 0 end) as b_delay_nopnac,
  sum(case when delay=0 and pnac=1 then 1 else 0 end) as c_early_pnac,
  sum(case when delay=0 and pnac=0 then 1 else 0 end) as d_early_nopnac,
  round((sum(case when delay=1 and pnac=1 then 1 else 0 end)*1.0
        * sum(case when delay=0 and pnac=0 then 1 else 0 end))
        / nullif(sum(case when delay=1 and pnac=0 then 1 else 0 end)*1.0
        * sum(case when delay=0 and pnac=1 then 1 else 0 end),0), 2) as crude_or,
  round(avg(case when delay=1 then meanfeed end)::numeric,1) as feed_delay,
  round(avg(case when delay=0 then meanfeed end)::numeric,1) as feed_early
from coh;
