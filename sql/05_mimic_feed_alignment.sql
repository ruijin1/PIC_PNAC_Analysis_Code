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
  select icustay_id, min(charttime) first_pn, count(distinct date(charttime)) d
  from mimiciii.inputevents_cv where itemid in (select itemid from pnitem) group by 1
),
coh as (
  select i.icustay_id, pn.first_pn, pn.d,
         extract(epoch from (pn.first_pn - p.dob))/86400.0 as age_d,
         case when extract(epoch from (pn.first_pn - p.dob))/86400.0 > 3 then 1 else 0 end as delay
  from mimiciii.icustays i
  join pn on pn.icustay_id = i.icustay_id
  join mimiciii.patients p on p.subject_id = i.subject_id
  where i.first_careunit = 'NICU'
    and extract(epoch from (pn.first_pn - p.dob))/86400.0 between -1 and 400
),
feed_day as (
  select c.icustay_id, date(c.charttime) as fdate, avg(c.valuenum) as f
  from mimiciii.chartevents c
  where c.itemid = 3663 and c.valuenum is not null and c.valuenum between 0 and 400
  group by 1,2
),
same_day as (
  select coh.icustay_id, coh.delay, fd.f
  from coh join feed_day fd
    on fd.icustay_id = coh.icustay_id and fd.fdate = date(coh.first_pn)
),
near3 as (
  select coh.icustay_id, coh.delay, avg(fd.f) as f, count(*) as nrec
  from coh join feed_day fd
    on fd.icustay_id = coh.icustay_id
   and abs(fd.fdate - date(coh.first_pn)) <= 2
  group by 1,2
)
select 'same_day' as window,
       sum(case when delay=1 then 1 else 0 end) as n_delay,
       sum(case when delay=0 then 1 else 0 end) as n_early,
       round(avg(case when delay=1 then f end)::numeric,1) as mean_delay,
       round(avg(case when delay=0 then f end)::numeric,1) as mean_early,
       round((percentile_cont(0.5) within group (order by case when delay=1 then f end))::numeric,1) as med_delay,
       round((percentile_cont(0.5) within group (order by case when delay=0 then f end))::numeric,1) as med_early
from same_day
union all
select 'pm2_days',
       sum(case when delay=1 then 1 else 0 end),
       sum(case when delay=0 then 1 else 0 end),
       round(avg(case when delay=1 then f end)::numeric,1),
       round(avg(case when delay=0 then f end)::numeric,1),
       round((percentile_cont(0.5) within group (order by case when delay=1 then f end))::numeric,1),
       round((percentile_cont(0.5) within group (order by case when delay=0 then f end))::numeric,1)
from near3;
