-- Export the analytic cohort with cumulative amino acid and lipid dose (DUA-restricted; output is NOT included).
-- Usage: psql -v out_csv=./data/pn_cohort2.csv -f sql/02_export_cohort_with_dose.sql
\pset pager off
\pset border 0
set statement_timeout = '280s';

create temp table pn_aa as
select p.hadm_id, p.subject_id, min(p.startdate) first_start, min(date(p.startdate)) first_day
from prescriptions p
where p.hadm_id in (select hadm_id from icustays where first_careunit='NICU')
  and p.drug_name ilike '%Pediatric Compound Amino Acid%'
group by 1,2;

create temp table pn_age as
select a.hadm_id, a.subject_id, a.first_start, a.first_day,
       extract(epoch from (a.first_start - pt.dob))/86400.0 age_d
from pn_aa a join patients pt using(subject_id);

create temp table wt as
select c.hadm_id, c.charttime, c.valuenum::numeric w
from chartevents c
where c.itemid = '1014' and c.valuenum between 0.3 and 8
  and c.hadm_id in (select hadm_id from icustays where first_careunit='NICU');

create temp table dd as
select distinct hadm_id, startdate, dose_val_rx::numeric ml
from prescriptions
where drug_name ilike '%Pediatric Compound Amino Acid%' and dose_unit_rx = 'ml'
  and hadm_id in (select hadm_id from pn_aa);

create temp table daydose as
select hadm_id, date(startdate) d, sum(ml) total_ml from dd group by 1,2;

-- cumulative amino acid (g) per admission, dedup already applied
create temp table aa_cum as
select hadm_id, sum(ml)*0.06 as aa_g, count(*) days from dd group by 1;

-- lipid: dedup, exclude fish-oil (10%), assume 20%
create temp table ld as
select distinct hadm_id, startdate, dose_val_rx::numeric ml
from prescriptions
where drug_name ilike '%fat emulsion%' and drug_name not ilike '%fish oil%'
  and dose_unit_rx = 'ml' and hadm_id in (select hadm_id from pn_aa);

create temp table lipid_cum as
select hadm_id, sum(ml)*0.20 as lipid_g, count(distinct date(startdate)) days from ld group by 1;

create temp table base as
select a.hadm_id, a.subject_id, a.age_d, a.first_day,
       dd.total_ml, w.w,
       dd.total_ml * 0.06 / w.w as gkgd,
       ac.aa_g / w.w as aa_cum_gkg,
       lc.lipid_g / w.w as lipid_cum_gkg,
       ac.days as aa_days, lc.days as lipid_days
from pn_age a
join daydose dd on dd.hadm_id = a.hadm_id and dd.d = a.first_day
join lateral (
  select x.w from wt x
  where x.hadm_id = a.hadm_id
    and abs(extract(epoch from (x.charttime - a.first_start)))/86400.0 <= 2
  order by abs(extract(epoch from (x.charttime - a.first_start))) limit 1
) w on true
join aa_cum ac on ac.hadm_id = a.hadm_id
left join lipid_cum lc on lc.hadm_id = a.hadm_id
where a.age_d between -1 and 400;

create temp table pnm as
select hadm_id, count(distinct date(startdate)) d_cnt,
       (max(date(startdate)) - min(date(startdate)) + 1) d_span
from dd group by 1;

create temp table db as
select hadm_id, max(valuenum) mx from labevents
where itemid = 5042 and valuenum between 0 and 1000 group by 1;

create temp table dic as
select x.hadm_id,
  max(case when y.icd10_code like 'P77%' then 1 else 0 end) nec,
  max(case when y.icd10_code like 'P36%' then 1 else 0 end) sepsis,
  max(case when y.icd10_code like 'P07%' then 1 else 0 end) preterm,
  max(case when y.icd10_code like 'P22%' then 1 else 0 end) rds
from diagnoses_icd x join d_icd_diagnoses y on y.icd10_code_cn = x.icd10_code_cn
where x.hadm_id in (select hadm_id from base) group by 1;

create temp table surg as
select distinct hadm_id, 1 as surgery from surgery_info
where hadm_id in (select hadm_id from base);

\copy (select b.hadm_id, b.subject_id, p.gender, round(b.age_d::numeric,2) as age_pn_start_d, round(b.w::numeric,3) as bw_kg, round(b.gkgd::numeric,3) as aa_first_gkgd, round(b.aa_cum_gkg::numeric,2) as aa_cum_gkg, round(b.lipid_cum_gkg::numeric,2) as lipid_cum_gkg, b.aa_days, b.lipid_days, m.d_cnt as pn_days_cnt, m.d_span as pn_days_span, round(db.mx::numeric,1) as dbil_max_umol, case when m.d_span >= 14 and db.mx > 34.2 then 1 else 0 end as pnac_main, case when m.d_cnt >= 14 and db.mx > 34.2 then 1 else 0 end as pnac_cnt, coalesce(i.los,0) as los_days, coalesce(a.hospital_expire_flag,0) as died, coalesce(dc.nec,0) as nec, coalesce(dc.sepsis,0) as sepsis, coalesce(dc.preterm,0) as preterm, coalesce(sg.surgery,0) as surgery from base b join patients p using(subject_id) left join pnm m using(hadm_id) left join db using(hadm_id) left join dic dc using(hadm_id) left join surg sg using(hadm_id) left join (select hadm_id as ihadm, sum(los) as los from icustays group by 1) i on i.ihadm = b.hadm_id left join admissions a using(hadm_id) order by b.hadm_id) to :'out_csv' with csv header;

\echo '=== COHORT2 ==='
select count(*) n,
 count(*) filter (where lipid_cum_gkg is not null) has_lipid,
 round(percentile_cont(0.5) within group (order by aa_cum_gkg)::numeric,1) med_aa_cum,
 round(percentile_cont(0.5) within group (order by lipid_cum_gkg)::numeric,1) med_lipid_cum
from base;
