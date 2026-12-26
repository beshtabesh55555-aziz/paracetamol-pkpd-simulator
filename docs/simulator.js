/* ==========================================================================
   Paracetamol Multi-Scale PK/PD & Hepatocyte GSH-NAPQI Simulator
   Part A — Scientific RK4 Core (100% Parity with core/paracetamol_model.py)
   Author: Ma'ripov Aziz Maxsud o'g'li (Tashkent Pharmaceutical Institute)
   ========================================================================== */

const MW_PARACETAMOL = 151.163;
const NAPQI_UMOL_PER_MG = 1000.0 / MW_PARACETAMOL;

const KM_GLUC = 85.0;
const KM_SULF = 38.0;
const KM_CYP = 450.0;

const THERAPEUTIC_MIN_MG_L = 10.0;
const THERAPEUTIC_MAX_MG_L = 20.0;
const CRITICAL_GSH_THRESHOLD_PCT = 30.0;

function defaultParams() {
  return {
    weight_kg: 70.0,
    dose_mg: 1000.0,
    n_doses: 1,
    dose_interval_h: 6.0,
    bioavailability: 0.90,
    ka_per_h: 2.2,
    vd_l_per_kg: 0.85,
    half_life_ref_h: 2.0,
    cyp2e1_factor: 1.0,
    renal_factor: 1.0,
    gsh_baseline_pct: 100.0,
    hepatic_gsh_pool_umol: 5200.0,
    k_gsh_turn_per_h: 0.14,
    k_conj_per_umol_h: 0.015,
    k_adduct_per_h: 1.0,
    nac_enabled: false,
    nac_start_h: 4.5,
    nac_duration_h: 16.0,
    nac_boost_umol_per_h: 4000.0,
    k_nac_direct_per_h: 25.0,
    ke0_per_h: 1.4,
    ec50_mg_l: 10.0,
    hill_n: 1.6,
    emax_pct: 100.0,
    t_end_h: 24.0,
    dt_h: 0.02,
  };
}

function analyticalOneCompartmentConcentration(t_h, rawParams) {
  const p = { ...defaultParams(), ...(rawParams || {}) };
  const vd_l = p.vd_l_per_kg * p.weight_kg;
  const ke = Math.LN2 / p.half_life_ref_h;
  const ka = p.ka_per_h;
  const n = Math.max(1, Math.round(p.n_doses));
  let conc = 0.0;
  for (let k = 0; k < n; k++) {
    const tk = t_h - k * p.dose_interval_h;
    if (tk <= 0) continue;
    if (Math.abs(ka - ke) < 1e-8) {
      conc += (p.bioavailability * p.dose_mg * ka * tk * Math.exp(-ke * tk)) / vd_l;
    } else {
      conc +=
        ((p.bioavailability * p.dose_mg * ka) / (vd_l * (ka - ke))) *
        (Math.exp(-ke * tk) - Math.exp(-ka * tk));
    }
  }
  return conc;
}

function rumackMatthewLine(t_h, lineAt4h = 150.0) {
  if (t_h < 4.0 || t_h > 24.0) return null;
  return lineAt4h * Math.pow(2.0, -(t_h - 4.0) / 4.0);
}

function pathwayRatesMgH(c_mg_l, params, linearPkOnly = false) {
  const c = Math.max(0.0, c_mg_l);
  const vd_l = params.vd_l_per_kg * params.weight_kg;
  const ke_ref = Math.LN2 / params.half_life_ref_h;
  const cl_tot_ref = ke_ref * vd_l;

  const cl_gluc0 = 0.55 * cl_tot_ref;
  const cl_sulf0 = 0.30 * cl_tot_ref;
  const cl_cyp0 = 0.10 * cl_tot_ref * params.cyp2e1_factor;
  const cl_renal = 0.05 * cl_tot_ref * params.renal_factor;

  if (linearPkOnly) {
    return [
      0.55 * cl_tot_ref * c,
      0.30 * cl_tot_ref * c,
      0.10 * cl_tot_ref * c,
      0.05 * cl_tot_ref * c,
    ];
  }
  return [
    (cl_gluc0 * KM_GLUC * c) / (KM_GLUC + c),
    (cl_sulf0 * KM_SULF * c) / (KM_SULF + c),
    (cl_cyp0 * KM_CYP * c) / (KM_CYP + c),
    cl_renal * c,
  ];
}

function simulateParacetamol(rawParams, linearPkOnly = false) {
  const params = { ...defaultParams(), ...(rawParams || {}) };
  const vd_l = params.vd_l_per_kg * params.weight_kg;
  const dt = params.dt_h;
  const nSteps = Math.round(params.t_end_h / dt) + 1;
  const gshTarget = params.hepatic_gsh_pool_umol * (params.gsh_baseline_pct / 100.0);

  let state = [0, 0, 0, gshTarget, 0, 0, 0, 0, 0, 0];

  const doseSteps = new Map();
  for (let k = 0; k < Math.round(params.n_doses); k++) {
    const stepIdx = Math.round((k * params.dose_interval_h) / dt);
    doseSteps.set(stepIdx, (doseSteps.get(stepIdx) || 0) + params.bioavailability * params.dose_mg);
  }

  const time_h = [];
  const gut_mg = [];
  const plasma_mg_l = [];
  const effect_site_mg_l = [];
  const analgesic_effect_pct = [];
  const rumack_150_mg_l = [];
  const rumack_200_mg_l = [];
  const gsh_pct = [];
  const napqi_umol = [];
  const adduct_umol = [];
  const hepatotoxicity_index_pct = [];
  const pathway_rates_mg_h = {
    glucuronidation: [],
    sulfation: [],
    cyp2e1_napqi: [],
    renal: [],
  };

  function deriv(t, y) {
    const a_gut = Math.max(0.0, y[0]);
    const a_cent = Math.max(0.0, y[1]);
    const ce = Math.max(0.0, y[2]);
    const gsh = Math.max(0.0, y[3]);
    const napqi = Math.max(0.0, y[4]);

    const c_plasma = a_cent / vd_l;
    const [r_gluc, r_sulf, r_cyp, r_ren] = pathwayRatesMgH(c_plasma, params, linearPkOnly);

    const da_gut = -params.ka_per_h * a_gut;
    const da_cent = params.ka_per_h * a_gut - (r_gluc + r_sulf + r_cyp + r_ren);
    const dce = params.ke0_per_h * (c_plasma - ce);

    const nac_active =
      Boolean(params.nac_enabled) &&
      t >= params.nac_start_h &&
      t <= params.nac_start_h + params.nac_duration_h;

    const r_napqi_form = r_cyp * NAPQI_UMOL_PER_MG;
    const r_conj = params.k_conj_per_umol_h * napqi * gsh;
    const r_nac_direct = nac_active ? params.k_nac_direct_per_h * napqi : 0.0;
    const r_adduct = params.k_adduct_per_h * napqi;

    const r_gsh_homeo = params.k_gsh_turn_per_h * Math.max(0.0, gshTarget - gsh);
    const r_gsh_nac = nac_active
      ? params.nac_boost_umol_per_h * Math.max(0.0, 1.0 - gsh / params.hepatic_gsh_pool_umol)
      : 0.0;

    const dgsh = r_gsh_homeo + r_gsh_nac - r_conj;
    const dnapqi = r_napqi_form - r_conj - r_nac_direct - r_adduct;
    const dadduct = r_adduct;

    return [da_gut, da_cent, dce, dgsh, dnapqi, dadduct, r_gluc, r_sulf, r_cyp, r_ren];
  }

  for (let step = 0; step < nSteps; step++) {
    const t = step * dt;
    if (doseSteps.has(step)) {
      state[0] += doseSteps.get(step);
    }

    const c_plasma = Math.max(0.0, state[1]) / vd_l;
    const ce = Math.max(0.0, state[2]);
    const gsh = Math.max(0.0, state[3]);
    const napqi = Math.max(0.0, state[4]);
    const adduct = Math.max(0.0, state[5]);

    const effect_pct =
      ce > 0
        ? (params.emax_pct * Math.pow(ce, params.hill_n)) /
          (Math.pow(params.ec50_mg_l, params.hill_n) + Math.pow(ce, params.hill_n))
        : 0.0;
    const hepato = (100.0 * adduct) / (2500.0 + adduct);

    time_h.push(t);
    gut_mg.push(state[0]);
    plasma_mg_l.push(c_plasma);
    effect_site_mg_l.push(ce);
    analgesic_effect_pct.push(effect_pct);
    rumack_150_mg_l.push(rumackMatthewLine(t, 150.0));
    rumack_200_mg_l.push(rumackMatthewLine(t, 200.0));
    gsh_pct.push((100.0 * gsh) / params.hepatic_gsh_pool_umol);
    napqi_umol.push(napqi);
    adduct_umol.push(adduct);
    hepatotoxicity_index_pct.push(hepato);

    const [rg, rs, rc, rr] = pathwayRatesMgH(c_plasma, params, linearPkOnly);
    pathway_rates_mg_h.glucuronidation.push(rg);
    pathway_rates_mg_h.sulfation.push(rs);
    pathway_rates_mg_h.cyp2e1_napqi.push(rc);
    pathway_rates_mg_h.renal.push(rr);

    if (step < nSteps - 1) {
      const k1 = deriv(t, state);
      const y2 = state.map((y, i) => y + 0.5 * dt * k1[i]);
      const k2 = deriv(t + 0.5 * dt, y2);
      const y3 = state.map((y, i) => y + 0.5 * dt * k2[i]);
      const k3 = deriv(t + 0.5 * dt, y3);
      const y4 = state.map((y, i) => y + dt * k3[i]);
      const k4 = deriv(t + dt, y4);
      state = state.map((y, i) =>
        Math.max(0.0, y + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]))
      );
    }
  }

  let cmax = -Infinity;
  let tmax = 0.0;
  for (let i = 0; i < plasma_mg_l.length; i++) {
    if (plasma_mg_l[i] > cmax) {
      cmax = plasma_mg_l[i];
      tmax = time_h[i];
    }
  }

  let auc = 0.0;
  for (let i = 1; i < time_h.length; i++) {
    auc += 0.5 * (plasma_mg_l[i] + plasma_mg_l[i - 1]) * (time_h[i] - time_h[i - 1]);
  }

  const lastDoseTime = (params.n_doses - 1) * params.dose_interval_h;
  const xs = [];
  const ys = [];
  for (let i = 0; i < time_h.length; i++) {
    if (time_h[i] >= lastDoseTime + 3.0 && plasma_mg_l[i] > 0.5) {
      xs.push(time_h[i]);
      ys.push(Math.log(plasma_mg_l[i]));
    }
  }
  let effective_half_life = params.half_life_ref_h;
  if (xs.length >= 2) {
    const n = xs.length;
    const sumX = xs.reduce((a, b) => a + b, 0);
    const sumY = ys.reduce((a, b) => a + b, 0);
    const sumXX = xs.reduce((a, x) => a + x * x, 0);
    const sumXY = xs.reduce((a, x, idx) => a + x * ys[idx], 0);
    const denom = n * sumXX - sumX * sumX;
    if (Math.abs(denom) > 1e-12) {
      const slope = (n * sumXY - sumX * sumY) / denom;
      if (slope < 0) effective_half_life = Math.LN2 / -slope;
    }
  }

  const peak_effect = Math.max(...analgesic_effect_pct);
  const time_in_therapeutic =
    plasma_mg_l.filter((c) => c >= THERAPEUTIC_MIN_MG_L && c <= THERAPEUTIC_MAX_MG_L).length * dt;
  const min_gsh_pct = Math.min(...gsh_pct);
  const time_below_30 = gsh_pct.filter((g) => g < CRITICAL_GSH_THRESHOLD_PCT).length * dt;
  const final_adduct = adduct_umol[adduct_umol.length - 1];
  const max_hepato_index = Math.max(...hepatotoxicity_index_pct);

  const totalCleared = state[6] + state[7] + state[8] + state[9];
  const fractions =
    totalCleared > 0
      ? {
          glucuronidation: (100.0 * state[6]) / totalCleared,
          sulfation: (100.0 * state[7]) / totalCleared,
          cyp2e1_napqi: (100.0 * state[8]) / totalCleared,
          renal: (100.0 * state[9]) / totalCleared,
        }
      : { glucuronidation: 0, sulfation: 0, cyp2e1_napqi: 0, renal: 0 };

  const exceeds_150 =
    params.n_doses === 1 &&
    plasma_mg_l.some((c, i) => rumack_150_mg_l[i] !== null && c > rumack_150_mg_l[i]);

  let risk = "SAFE";
  if (min_gsh_pct < 15.0 || final_adduct >= 1500.0) {
    risk = "SEVERE_HEPATOTOXICITY";
  } else if (min_gsh_pct < CRITICAL_GSH_THRESHOLD_PCT || exceeds_150) {
    risk = "HEPATOTOXIC_RISK";
  } else if (min_gsh_pct < 60.0 || cmax > 30.0) {
    risk = "CAUTION";
  }

  return {
    params,
    time_h,
    gut_mg,
    plasma_mg_l,
    effect_site_mg_l,
    analgesic_effect_pct,
    rumack_150_mg_l,
    rumack_200_mg_l,
    gsh_pct,
    napqi_umol,
    adduct_umol,
    hepatotoxicity_index_pct,
    pathway_rates_mg_h,
    summary: {
      cmax_mg_l: cmax,
      tmax_h: tmax,
      auc_0_t_mg_h_l: auc,
      effective_half_life_h: effective_half_life,
      peak_effect_pct: peak_effect,
      time_in_therapeutic_window_h: time_in_therapeutic,
      min_gsh_pct,
      time_below_30pct_gsh_h: time_below_30,
      final_adduct_umol: final_adduct,
      max_hepatotoxicity_index_pct: max_hepato_index,
      pathway_fractions_pct: fractions,
      exceeds_rumack_150: exceeds_150,
      risk_level: risk,
    },
  };
}

const CLINICAL_PRESETS = {
  therapeutic_standard: {
    label_en: "Standard Therapeutic (1 g q6h)",
    label_uz: "Standart Terapevtik (1 g har 6 s)",
    description_en: "1000 mg oral q6h × 4 doses (4 g/24 h max recommended adult regimen). Safe GSH reserve (>85%) & steady analgesia.",
    description_uz: "1000 mg ichishga har 6 soatda × 4 marta (kattalar uchun sutkalik 4 g me'yor). Jigar GSH zaxirasi xavfsiz (>85%) va barqaror analgeziya.",
    params: { dose_mg: 1000.0, n_doses: 4, dose_interval_h: 6.0 },
  },
  acute_overdose: {
    label_en: "Acute Overdose (15 g)",
    label_uz: "O'tkir Zaharlanish (15 g)",
    description_en: "Single 15 g toxic ingestion without NAC — sulfation & glucuronidation saturate, plasma crosses Rumack-Matthew 150-line, hepatic GSH collapses <30%.",
    description_uz: "NAC antidotisiz bir martalik 15 g toksik doza — kon'yugatsiya to'yinadi, plazma Rumack-Matthew 150-chizig'idan oshadi, GSH <30% ga qulaydi.",
    params: { dose_mg: 15000.0, n_doses: 1, nac_enabled: false },
  },
  high_risk_hepatocyte: {
    label_en: "High-Risk Hepatocyte",
    label_uz: "Yuqori Xavfli Gepatotsit",
    description_en: "Supratherapeutic dosing (2 g q6h × 3) with chronic CYP2E1 induction (2.4×) and depleted baseline GSH (50% — malnutrition/fasting).",
    description_uz: "CYP2E1 induksiyasi (2.4×) va past boshlang'ich GSH (50% — malnutritsiya/ochlik) fonida 2 g har 6 soatda × 3 marta qabul qilish.",
    params: { dose_mg: 2000.0, n_doses: 3, dose_interval_h: 6.0, cyp2e1_factor: 2.4, gsh_baseline_pct: 50.0 },
  },
  timely_nac_rescue: {
    label_en: "Timely NAC Rescue (4.5 h)",
    label_uz: "O'z Vaqtida NAC (4.5 s)",
    description_en: "15 g acute overdose treated with IV N-acetylcysteine at 4.5 h (within 8 h golden window) — replenishes GSH & prevents >80% of mitochondrial adducts.",
    description_uz: "15 g o'tkir zaharlanishda 8 soatlik 'oltin oyna' ichida (4.5-soatda) boshlangan IV N-atsetilsistein (NAC) — GSH ni tiklaydi va adduktlarni >80% kamaytiradi.",
    params: { dose_mg: 15000.0, n_doses: 1, nac_enabled: true, nac_start_h: 4.5, nac_duration_h: 16.0 },
  },
  delayed_nac_rescue: {
    label_en: "Delayed NAC Rescue (16 h)",
    label_uz: "Kechikkan NAC (16 s)",
    description_en: "15 g acute overdose where NAC initiation is delayed to 16 h — irreversible covalent mitochondrial protein adducts have already formed.",
    description_uz: "15 g o'tkir zaharlanishda NAC terapiyasi 16-soatgacha kechikib boshlanishi — qaytmas mitoxondrial oqsil adduktlari allaqachon hosil bo'lgan.",
    params: { dose_mg: 15000.0, n_doses: 1, nac_enabled: true, nac_start_h: 16.0, nac_duration_h: 16.0 },
  },
};

function getPresetParams(presetId) {
  const preset = CLINICAL_PRESETS[presetId];
  if (!preset) throw new Error(`Unknown preset: ${presetId}`);
  return { ...defaultParams(), ...preset.params };
}

globalThis.ParacetamolModel = {
  MW_PARACETAMOL,
  NAPQI_UMOL_PER_MG,
  KM_GLUC,
  KM_SULF,
  KM_CYP,
  THERAPEUTIC_MIN_MG_L,
  THERAPEUTIC_MAX_MG_L,
  CRITICAL_GSH_THRESHOLD_PCT,
  defaultParams,
  analyticalOneCompartmentConcentration,
  rumackMatthewLine,
  pathwayRatesMgH,
  simulateParacetamol,
  CLINICAL_PRESETS,
  getPresetParams,
};

if (typeof module !== "undefined" && module.exports) {
  module.exports = globalThis.ParacetamolModel;
}


if (typeof document !== "undefined") {
  (() => {
    const I18N = {
      en: {
        app_title: "Paracetamol Multi-Scale PK/PD & Hepatocyte GSH-NAPQI Simulator",
        app_subtitle: "Mechanistic Whole-Body ADME, CNS COX Inhibition & Hepatic Toxicity Interactive Platform",
        author_line: "Ma'ripov Aziz Maxsud o'g'li • Tashkent Pharmaceutical Institute (BPharm Candidate, FI-509A)",
        btn_export_json: "Export JSON",
        btn_print_report: "Print / PDF Report",
        lbl_presets: "Clinical Scenarios:",
        lbl_dosing_regimen: "1. Oral Dosing Regimen",
        lbl_dose_mg: "Single Dose (mg)",
        lbl_n_doses: "Number of Doses",
        lbl_dose_interval: "Dosing Interval (h)",
        lbl_weight_kg: "Body Weight (kg)",
        lbl_pk_cellular: "2. PK & Hepatocyte Reserve",
        lbl_ka: "Absorption Rate k_a (h⁻¹)",
        lbl_half_life: "Baseline PK Half-Life t₁/₂ (h)",
        lbl_cyp2e1: "CYP2E1 Induction Factor (×)",
        lbl_gsh_base: "Baseline Hepatic GSH (%)",
        lbl_nac_rescue: "3. N-Acetylcysteine (NAC) Antidote",
        lbl_enable_nac: "Administer IV NAC Antidote",
        lbl_nac_start: "NAC Initiation Time (h post-dose)",
        lbl_linear_overlay: "Compare Linear 1-Comp Bateman Curve",
        btn_reset: "Reset to Standard Therapeutic",
        kpi_halflife: "Apparent t₁/₂",
        kpi_effect: "Peak Analgesia",
        kpi_min_gsh: "Min Hepatic GSH",
        kpi_adducts: "NAPQI Adducts",
        chart_pk_title: "Organism Scale — Plasma PK C(t), Effect-Site Ce(t) & Rumack-Matthew Nomogram",
        chart_pd_title: "Cellular Scale — CNS Analgesia (%), Hepatic GSH (%) & Hepatotoxicity Index",
        svg_adme_title: "Organism Scale — Whole-Body ADME & Parallel Organ Distribution",
        svg_oral: "Oral Dose",
        svg_gi_tract: "GI Lumen",
        svg_plasma: "Blood Plasma",
        svg_cns: "CNS (COX/PGHS)",
        svg_liver: "Liver (~95%)",
        svg_kidney: "Kidneys (~5%)",
        svg_hepatocyte_title: "Cellular Scale — Hepatocyte Metabolic Saturation, GSH Shield & NAC Rescue",
        svg_hep_gluc: "UGT Glucuronidation (~55%)",
        svg_hep_sulf: "SULT Sulfation (~30%, Km=38)",
        svg_hep_cyp: "CYP2E1 → Reactive NAPQI",
        svg_hep_gsh_pool: "Hepatic GSH Pool",
        svg_hep_crit: "30% Critical",
        svg_hep_detox: "GST Detoxification",
        svg_hep_mercapt: "Safe Mercapturate",
        svg_hep_mito: "Mitochondrial Adducts",
        pw_gluc: "UGT Glucuronidation",
        pw_sulf: "SULT Sulfation",
        pw_cyp: "CYP2E1 → NAPQI",
        pw_renal: "Unchanged Renal",
        roadmap_title: "Multi-Scale Research & Translational Architecture Roadmap",
        stage1_tag: "Stage 1 • Current MVP",
        stage1_title: "Mechanistic Multi-Scale PK/PD-GSH Core",
        stage1_desc: "Coupled RK4 whole-body ADME, saturable hepatic conjugation, CNS COX/PGHS Hill PD, GSH depletion (<30% threshold), and NAC rescue validated against clinical nomograms.",
        stage2_tag: "Stage 2 • 3–12 Months",
        stage2_title: "Interactive University Pharmacology Lab",
        stage2_desc: "Multi-drug curriculum platform (NSAIDs, antibiotics, cardiovascular agents) in EN/UZ with virtual patient comorbidities, student quizzes, and instructor analytics.",
        stage3_tag: "Stage 3 • MSc → PhD Digital Twin",
        stage3_title: "CellGemma AI + Biosensor Clinical Twin",
        stage3_desc: "Integration of cellular foundation AI models (Google DeepMind CellGemma-E4B) and real-time diagnostic biosensors to predict patient-specific toxicity and reduce clinical trial attrition.",
        references_title: "Primary Literature & Pharmacometric Validation Sources",
        risk_SAFE: "SAFE • THERAPEUTIC",
        risk_CAUTION: "CAUTION • SUPRATHERAPEUTIC",
        risk_HEPATOTOXIC_RISK: "HEPATOTOXIC RISK",
        risk_SEVERE_HEPATOTOXICITY: "SEVERE HEPATOTOXICITY",
        msg_SAFE: "Hepatic GSH remains well above the 30% safety threshold; NAPQI is efficiently detoxified via GST conjugation.",
        msg_CAUTION: "Elevated exposure or reduced hepatic GSH buffer (<60%); monitor cumulative 24 h dose and hepatic reserve.",
        msg_HEPATOTOXIC_RISK: "Crosses Rumack-Matthew 150-line or depletes hepatic GSH below 30% critical threshold — urgent NAC indicated.",
        msg_SEVERE_HEPATOTOXICITY: "Severe hepatic GSH collapse (<15%) with surge of covalent mitochondrial NAPQI protein adducts & necrosis risk.",
        sat_warn: "⚠ SULT Saturated!",
        nac_off: "NAC Antidote: OFF",
        nac_wait: "NAC Scheduled @ ",
        nac_on: "NAC INFUSION ACTIVE",
        analgesia_lbl: "Analgesia",
        injury_lbl: "Injury Index",
        snap_gi: "GI",
        snap_plasma: "Plasma",
        snap_analgesia: "Analgesia",
        snap_gsh: "GSH",
        leg_plasma: "Plasma C(t)",
        leg_ce: "CNS Ce(t)",
        leg_linear: "Linear Bateman",
        leg_rumack: "Rumack 150-Line",
        leg_therap: "Therapeutic 10–20",
        leg_gsh: "Hepatic GSH %",
        leg_eff: "CNS Analgesia %",
        leg_tox: "Toxicity Index %",
        axis_time: "Time post-first dose (hours)",
        axis_conc: "mg/L",
        axis_pct: "%"
      },
      uz: {
        app_title: "Paratsetamol Ko'p Masshtabli PK/PD va Gepatotsit GSH-NAPQI Simulyatori",
        app_subtitle: "Organizm ADME jarayonlari, MNT COX ingibitsiyasi va jigar toksikologiyasini interaktiv modellashtirish platformasi",
        author_line: "Ma'ripov Aziz Maxsud o'g'li • Toshkent farmatsevtika instituti (Bakalavr, FI-509A)",
        btn_export_json: "JSON Eksport",
        btn_print_report: "Hisobot / PDF Chop Etish",
        lbl_presets: "Klinik Stsenariylar:",
        lbl_dosing_regimen: "1. Dozalash Rejimi (Peroral)",
        lbl_dose_mg: "Bir martalik doza (mg)",
        lbl_n_doses: "Qabul qilishlar soni",
        lbl_dose_interval: "Dozalar oralig'i (soat)",
        lbl_weight_kg: "Tana vazni (kg)",
        lbl_pk_cellular: "2. PK va Gepatotsit Zaxirasi",
        lbl_ka: "So'rilish tezligi k_a (soat⁻¹)",
        lbl_half_life: "Bazaviy yarim chiqarilish t₁/₂ (s)",
        lbl_cyp2e1: "CYP2E1 induksiya koeffitsiyenti (×)",
        lbl_gsh_base: "Boshlang'ich jigar GSH zaxirasi (%)",
        lbl_nac_rescue: "3. N-Atsetilsistein (NAC) Antidoti",
        lbl_enable_nac: "IV NAC antidotini yuborish",
        lbl_nac_start: "NAC boshlanish vaqti (soat)",
        lbl_linear_overlay: "Chiziqli 1-komp. Bateman egri chizig'i",
        btn_reset: "Standart terapevtik rejimga qaytarish",
        kpi_halflife: "Samarali t₁/₂",
        kpi_effect: "Maks. Analgeziya",
        kpi_min_gsh: "Min. Jigar GSH",
        kpi_adducts: "NAPQI Adduktlari",
        chart_pk_title: "Organizm Darajasi — Plazma PK C(t), Effekt sohasi Ce(t) va Rumack-Matthew Nomogrammasi",
        chart_pd_title: "Hujayra Darajasi — MNT Analgeziya (%), Jigar GSH (%) va Gepatotoksiklik Indeksi",
        svg_adme_title: "Organizm Darajasi — ADME Oqimi va A'zolarga Parallel Taqsimlanish",
        svg_oral: "Peroral Doza",
        svg_gi_tract: "Oshqozon-Ichak",
        svg_plasma: "Qon Plazmasi",
        svg_cns: "MNT (COX/PGHS)",
        svg_liver: "Jigar (~95%)",
        svg_kidney: "Buyraklar (~5%)",
        svg_hepatocyte_title: "Hujayra Darajasi — Gepatotsit Metabolik To'yinishi, GSH Himoyasi va NAC Antidoti",
        svg_hep_gluc: "UGT Glukuronidatsiya (~55%)",
        svg_hep_sulf: "SULT Sulfatatsiya (~30%, Km=38)",
        svg_hep_cyp: "CYP2E1 → Faol NAPQI",
        svg_hep_gsh_pool: "Jigar GSH Zaxirasi",
        svg_hep_crit: "30% Kritik",
        svg_hep_detox: "GST Zararsizlantirish",
        svg_hep_mercapt: "Xavfsiz Merkapturat",
        svg_hep_mito: "Mitoxondrial Adduktlar",
        pw_gluc: "UGT Glukuronidatsiya",
        pw_sulf: "SULT Sulfatatsiya",
        pw_cyp: "CYP2E1 → NAPQI",
        pw_renal: "O'zgarmagan Buyrak",
        roadmap_title: "Ko'p Masshtabli Ilmiy Tadqiqot va Raqamli Egizak (Digital Twin) Yo'l Xaritasi",
        stage1_tag: "1-Bosqich • Joriy MVP",
        stage1_title: "Mexanistik Ko'p Masshtabli PK/PD-GSH Yadrosi",
        stage1_desc: "RK4 asosidagi ADME, to'yinuvchi jigar kon'yugatsiyasi, MNT COX/PGHS Hill PD modeli, GSH (<30% kritik chegara) va NAC terapiyasi.",
        stage2_tag: "2-Bosqich • 3–12 Oy",
        stage2_title: "Universitet Interaktiv Farmakologiya Laboratoriyasi",
        stage2_desc: "EN/UZ tillarida ko'p dorili virtual bemor stsenariylari, talabalar uchun nazorat testlari va o'qituvchi tahlil paneli.",
        stage3_tag: "3-Bosqich • MSc → PhD Raqamli Egizak",
        stage3_title: "CellGemma AI + Tibbiy Sensorli Klinik Raqamli Egizak",
        stage3_desc: "Hujayra darajasidagi sun'iy intellekt (Google DeepMind CellGemma-E4B) va diagnostik biosensorlar integratsiyasi orqali klinik sinov xarajatlarini qisqartirish.",
        references_title: "Ilmiy Adabiyotlar va Farmakometrik Validatsiya Manbalari",
        risk_SAFE: "XAVFSIZ • TERAPEVTIK",
        risk_CAUTION: "EHTIYOTKORLIK • YUQORI DOZA",
        risk_HEPATOTOXIC_RISK: "GEPATOTOKSIK XAVF",
        risk_SEVERE_HEPATOTOXICITY: "OG'IR GEPATOTOKSIKLIK",
        msg_SAFE: "Jigar GSH zaxirasi 30% xavfsiz chegaradan barqaror yuqori; NAPQI to'liq zararsizlantirilmoqda.",
        msg_CAUTION: "Plazma konsentratsiyasi oshgan yoki GSH buferi pasaygan (<60%); sutkalik dozani nazorat qiling.",
        msg_HEPATOTOXIC_RISK: "Rumack-Matthew 150-chizig'idan oshdi yoki jigar GSH <30% kritik chegaradan tushdi — shoshilinch NAC zarur.",
        msg_SEVERE_HEPATOTOXICITY: "Jigar GSH zaxirasi keskin tugashi (<15%), mitoxondrial oqsil adduktlari va gepatotsit nekrozi xavfi yuqori.",
        sat_warn: "⚠ SULT to'yindi!",
        nac_off: "NAC Antidoti: O'CHIQ",
        nac_wait: "NAC rejalangan: ",
        nac_on: "NAC INFUZIYASI FAOL",
        analgesia_lbl: "Analgeziya",
        injury_lbl: "Shikastlanish",
        snap_gi: "OIT",
        snap_plasma: "Plazma",
        snap_analgesia: "Analgeziya",
        snap_gsh: "GSH",
        leg_plasma: "Plazma C(t)",
        leg_ce: "MNT Ce(t)",
        leg_linear: "Chiziqli Bateman",
        leg_rumack: "Rumack 150-chizig'i",
        leg_therap: "Terapevtik 10–20",
        leg_gsh: "Jigar GSH %",
        leg_eff: "Analgeziya %",
        leg_tox: "Toksiklik %",
        axis_time: "Birinchi dozadan keyingi vaqt (soat)",
        axis_conc: "mg/L",
        axis_pct: "%"
      }
    };

    let curLang = "en";
    let activePresetId = "therapeutic_standard";
    let sim = null;
    let linearSeries = [];
    let currentTimeH = 4.0;
    let playing = false;
    let lastFrameTs = null;

    const t = (key) => (I18N[curLang] && I18N[curLang][key]) || key;
    const $ = (sel) => document.querySelector(sel);
    const $$ = (sel) => Array.from(document.querySelectorAll(sel));

    const inputs = {
      doseMg: $("#doseMgInput"),
      nDoses: $("#nDosesInput"),
      doseInterval: $("#doseIntervalInput"),
      weightKg: $("#weightKgInput"),
      ka: $("#kaInput"),
      halfLife: $("#halfLifeInput"),
      cyp2e1: $("#cyp2e1Input"),
      gshBase: $("#gshBaseInput"),
      nacEnabled: $("#nacEnabledInput"),
      nacStart: $("#nacStartInput"),
      linearOverlay: $("#showLinearOverlayInput")
    };

    const outputs = {
      doseMg: $("#doseMgVal"),
      nDoses: $("#nDosesVal"),
      doseInterval: $("#doseIntervalVal"),
      weightKg: $("#weightKgVal"),
      ka: $("#kaVal"),
      halfLife: $("#halfLifeVal"),
      cyp2e1: $("#cyp2e1Val"),
      gshBase: $("#gshBaseVal"),
      nacStart: $("#nacStartVal")
    };

    function formatInputBadges() {
      const hUnit = curLang === "uz" ? "s" : "h";
      outputs.doseMg.textContent = `${Number(inputs.doseMg.value)} mg`;
      outputs.nDoses.textContent = `${Number(inputs.nDoses.value)}×`;
      outputs.doseInterval.textContent = `${Number(inputs.doseInterval.value)} ${hUnit}`;
      outputs.weightKg.textContent = `${Number(inputs.weightKg.value)} kg`;
      outputs.ka.textContent = `${Number(inputs.ka.value).toFixed(1)} ${hUnit}⁻¹`;
      outputs.halfLife.textContent = `${Number(inputs.halfLife.value).toFixed(1)} ${hUnit}`;
      outputs.cyp2e1.textContent = `${Number(inputs.cyp2e1.value).toFixed(1)}×`;
      outputs.gshBase.textContent = `${Number(inputs.gshBase.value)}%`;
      outputs.nacStart.textContent = `${Number(inputs.nacStart.value).toFixed(1)} ${hUnit}`;
      inputs.nacStart.disabled = !inputs.nacEnabled.checked;
    }

    function readParamsFromUI() {
      return {
        ...defaultParams(),
        dose_mg: Number(inputs.doseMg.value),
        n_doses: Number(inputs.nDoses.value),
        dose_interval_h: Number(inputs.doseInterval.value),
        weight_kg: Number(inputs.weightKg.value),
        ka_per_h: Number(inputs.ka.value),
        half_life_ref_h: Number(inputs.halfLife.value),
        cyp2e1_factor: Number(inputs.cyp2e1.value),
        gsh_baseline_pct: Number(inputs.gshBase.value),
        nac_enabled: Boolean(inputs.nacEnabled.checked),
        nac_start_h: Number(inputs.nacStart.value)
      };
    }

    function writeParamsToUI(p) {
      inputs.doseMg.value = p.dose_mg;
      inputs.nDoses.value = p.n_doses;
      inputs.doseInterval.value = p.dose_interval_h;
      inputs.weightKg.value = p.weight_kg;
      inputs.ka.value = p.ka_per_h;
      inputs.halfLife.value = p.half_life_ref_h;
      inputs.cyp2e1.value = p.cyp2e1_factor;
      inputs.gshBase.value = p.gsh_baseline_pct;
      inputs.nacEnabled.checked = Boolean(p.nac_enabled);
      inputs.nacStart.value = p.nac_start_h;
      formatInputBadges();
    }

    function applyTranslations() {
      document.documentElement.lang = curLang;
      document.title = t("app_title");
      $("#langToggleBtn").textContent = curLang === "en" ? "🌐 EN | O'Z" : "🌐 O'Z | EN";
      formatInputBadges();
      $$("[data-i18n]").forEach((el) => {
        const key = el.getAttribute("data-i18n");
        if (I18N[curLang][key]) el.textContent = I18N[curLang][key];
      });
      $$(".preset-btn[data-preset]").forEach((btn) => {
        const pid = btn.getAttribute("data-preset");
        const preset = CLINICAL_PRESETS[pid];
        if (preset) {
          btn.textContent = curLang === "en" ? preset.label_en : preset.label_uz;
        }
      });
      updatePresetDescription();
      renderAll();
    }

    function updatePresetDescription() {
      const descEl = $("#presetDescription");
      if (!descEl) return;
      if (activePresetId && CLINICAL_PRESETS[activePresetId]) {
        const pr = CLINICAL_PRESETS[activePresetId];
        descEl.textContent = curLang === "en" ? pr.description_en : pr.description_uz;
      } else {
        descEl.textContent =
          curLang === "en"
            ? "Custom interactive regimen — adjust sliders or toggle NAC to explore multi-scale PK/PD-GSH dynamics."
            : "Maxsus interaktiv rejim — ko'p masshtabli PK/PD-GSH dinamikasini o'rganish uchun slayderlarni boshqaring.";
      }
    }

    function setKpiCard(cardSelector, valText, subText) {
      const card = $(cardSelector);
      if (!card) return;
      const v = card.querySelector(".kpi-value");
      const s = card.querySelector(".kpi-sub");
      if (v) v.textContent = valText;
      if (s && subText !== undefined) s.textContent = subText;
    }

    function recomputeSimulation() {
      formatInputBadges();
      const params = readParamsFromUI();
      sim = simulateParacetamol(params, false);
      linearSeries = sim.time_h.map((th) => analyticalOneCompartmentConcentration(th, params));
      renderAll();
    }

    function prepareCanvas(canvas) {
      const dpr = window.devicePixelRatio || 1;
      const cssW = canvas.clientWidth || 640;
      const cssH = Math.round(cssW * 0.50);
      if (canvas.width !== Math.round(cssW * dpr) || canvas.height !== Math.round(cssH * dpr)) {
        canvas.width = Math.round(cssW * dpr);
        canvas.height = Math.round(cssH * dpr);
      }
      const ctx = canvas.getContext("2d");
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      return { ctx, w: cssW, h: cssH };
    }

    function niceCeil(val) {
      if (val <= 25) return 25;
      if (val <= 40) return 40;
      if (val <= 80) return 80;
      if (val <= 160) return 160;
      if (val <= 220) return 220;
      return Math.ceil(val / 50) * 50;
    }

    let pkGeom = null;
    let pdGeom = null;

    function drawLegendRow(ctx, items, padLeft, rightLimit, topY = 12) {
      ctx.font = "10.5px sans-serif";
      ctx.textAlign = "left";
      ctx.textBaseline = "middle";
      let lx = padLeft;
      let ly = topY;
      items.forEach((it) => {
        const tw = ctx.measureText(it.label).width;
        const blockW = 14 + tw + 12;
        if (lx + blockW > rightLimit && lx > padLeft) {
          lx = padLeft;
          ly += 15;
        }
        ctx.fillStyle = it.color;
        ctx.fillRect(lx, ly - 2, 10, 4);
        ctx.fillStyle = "#334155";
        ctx.fillText(it.label, lx + 13, ly);
        lx += blockW;
      });
    }

    function measureLegendRows(ctx, items, padLeft, rightLimit) {
      ctx.font = "10.5px sans-serif";
      let lx = padLeft;
      let rows = 1;
      items.forEach((it) => {
        const blockW = 14 + ctx.measureText(it.label).width + 12;
        if (lx + blockW > rightLimit && lx > padLeft) {
          lx = padLeft;
          rows += 1;
        }
        lx += blockW;
      });
      return rows;
    }

    function drawPKCanvas() {
      const canvas = $("#pkCanvas");
      if (!canvas || !sim) return;
      const { ctx, w, h } = prepareCanvas(canvas);
      const showRumack = sim.params.n_doses === 1 || sim.summary.cmax_mg_l >= 50;
      const legItems = [
        { color: "#0284c7", label: t("leg_plasma") },
        { color: "#7c3aed", label: t("leg_ce") },
        { color: "#10b981", label: t("leg_therap") }
      ];
      if (inputs.linearOverlay.checked) legItems.push({ color: "#64748b", label: t("leg_linear") });
      if (showRumack) legItems.push({ color: "#e11d48", label: t("leg_rumack") });

      const legRows = measureLegendRows(ctx, legItems, 48, w - 8);
      const pad = { l: 48, r: 18, t: 16 + legRows * 16, b: 34 };
      const pw = w - pad.l - pad.r;
      const ph = h - pad.t - pad.b;

      const rawMax = Math.max(
        25,
        sim.summary.cmax_mg_l * 1.12,
        inputs.linearOverlay.checked ? Math.max(...linearSeries) * 1.08 : 0,
        showRumack && sim.summary.cmax_mg_l >= 80 ? 165 : 0
      );
      const yMax = niceCeil(rawMax);
      const tEnd = sim.params.t_end_h;
      const xOf = (th) => pad.l + (th / tEnd) * pw;
      const yOf = (c) => pad.t + ph - (Math.min(yMax, Math.max(0, c)) / yMax) * ph;
      pkGeom = { pad, pw, ph, tEnd, xOf, yOf };

      ctx.clearRect(0, 0, w, h);

      // Gridlines & Y labels
      ctx.font = "11px sans-serif";
      ctx.textAlign = "right";
      ctx.textBaseline = "middle";
      for (let i = 0; i <= 5; i++) {
        const yVal = (yMax * i) / 5;
        const y = yOf(yVal);
        ctx.strokeStyle = "#e2e8f0";
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(pad.l, y);
        ctx.lineTo(pad.l + pw, y);
        ctx.stroke();
        ctx.fillStyle = "#64748b";
        ctx.fillText(yVal.toFixed(0), pad.l - 6, y);
      }

      // X grid & labels
      ctx.textAlign = "center";
      ctx.textBaseline = "top";
      for (let th = 0; th <= 24; th += 4) {
        const x = xOf(th);
        ctx.strokeStyle = "#f1f5f9";
        ctx.beginPath();
        ctx.moveTo(x, pad.t);
        ctx.lineTo(x, pad.t + ph);
        ctx.stroke();
        ctx.fillStyle = "#64748b";
        ctx.fillText(`${th}h`, x, pad.t + ph + 6);
      }
      ctx.fillStyle = "#475569";
      ctx.fillText(t("axis_time"), pad.l + pw / 2, pad.t + ph + 20);

      // Therapeutic window 10-20 mg/L
      if (yMax >= 12) {
        const yTop = yOf(Math.min(yMax, THERAPEUTIC_MAX_MG_L));
        const yBot = yOf(THERAPEUTIC_MIN_MG_L);
        ctx.fillStyle = "rgba(16, 185, 129, 0.14)";
        ctx.fillRect(pad.l, yTop, pw, Math.max(1, yBot - yTop));
      }

      // Linear Bateman comparison overlay
      if (inputs.linearOverlay.checked) {
        ctx.strokeStyle = "#64748b";
        ctx.lineWidth = 1.6;
        ctx.setLineDash([5, 4]);
        ctx.beginPath();
        sim.time_h.forEach((th, i) => {
          const x = xOf(th);
          const y = yOf(linearSeries[i]);
          if (i === 0) ctx.moveTo(x, y);
          else ctx.lineTo(x, y);
        });
        ctx.stroke();
        ctx.setLineDash([]);
      }

      // Rumack-Matthew 150-line (exponential decay from 4h to 24h)
      if (showRumack) {
        ctx.strokeStyle = "#e11d48";
        ctx.lineWidth = 1.8;
        ctx.setLineDash([6, 4]);
        ctx.beginPath();
        let started = false;
        sim.time_h.forEach((th, i) => {
          const rm = sim.rumack_150_mg_l[i];
          if (rm !== null && rm <= yMax * 1.25) {
            const x = xOf(th);
            const y = yOf(rm);
            if (!started) {
              ctx.moveTo(x, y);
              started = true;
            } else {
              ctx.lineTo(x, y);
            }
          }
        });
        ctx.stroke();
        ctx.setLineDash([]);
      }

      // CNS Effect-site Ce(t)
      ctx.strokeStyle = "#7c3aed";
      ctx.lineWidth = 2.0;
      ctx.beginPath();
      sim.time_h.forEach((th, i) => {
        const x = xOf(th);
        const y = yOf(sim.effect_site_mg_l[i]);
        if (i === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      });
      ctx.stroke();

      // Plasma C(t)
      ctx.strokeStyle = "#0284c7";
      ctx.lineWidth = 2.6;
      ctx.beginPath();
      sim.time_h.forEach((th, i) => {
        const x = xOf(th);
        const y = yOf(sim.plasma_mg_l[i]);
        if (i === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      });
      ctx.stroke();

      // Playhead cursor
      const idx = Math.min(sim.time_h.length - 1, Math.max(0, Math.round(currentTimeH / sim.params.dt_h)));
      const hx = xOf(sim.time_h[idx]);
      ctx.strokeStyle = "#f59e0b";
      ctx.lineWidth = 1.6;
      ctx.beginPath();
      ctx.moveTo(hx, pad.t);
      ctx.lineTo(hx, pad.t + ph);
      ctx.stroke();

      ctx.fillStyle = "#0284c7";
      ctx.beginPath();
      ctx.arc(hx, yOf(sim.plasma_mg_l[idx]), 4, 0, Math.PI * 2);
      ctx.fill();

      // Legend cleanly above plot area (never overlaps curves or clips right edge)
      drawLegendRow(ctx, legItems, pad.l, w - 8, 11);
    }

    function drawPDCanvas() {
      const canvas = $("#pdGshCanvas");
      if (!canvas || !sim) return;
      const { ctx, w, h } = prepareCanvas(canvas);
      const seriesListPreview = [
        { label: t("leg_gsh") },
        { label: t("leg_eff") },
        { label: t("leg_tox") }
      ];
      const pdLegRows = measureLegendRows(ctx, seriesListPreview, 44, w - 8);
      const pad = { l: 44, r: 18, t: 16 + pdLegRows * 16, b: 34 };
      const pw = w - pad.l - pad.r;
      const ph = h - pad.t - pad.b;
      const tEnd = sim.params.t_end_h;
      const xOf = (th) => pad.l + (th / tEnd) * pw;
      const yOf = (pct) => pad.t + ph - (Math.min(105, Math.max(0, pct)) / 100) * ph;
      pdGeom = { pad, pw, ph, tEnd, xOf, yOf };

      ctx.clearRect(0, 0, w, h);

      ctx.font = "11px sans-serif";
      ctx.textAlign = "right";
      ctx.textBaseline = "middle";
      for (let pct = 0; pct <= 100; pct += 20) {
        const y = yOf(pct);
        ctx.strokeStyle = "#e2e8f0";
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(pad.l, y);
        ctx.lineTo(pad.l + pw, y);
        ctx.stroke();
        ctx.fillStyle = "#64748b";
        ctx.fillText(`${pct}%`, pad.l - 6, y);
      }

      ctx.textAlign = "center";
      ctx.textBaseline = "top";
      for (let th = 0; th <= 24; th += 4) {
        const x = xOf(th);
        ctx.fillStyle = "#64748b";
        ctx.fillText(`${th}h`, x, pad.t + ph + 6);
      }
      ctx.fillStyle = "#475569";
      ctx.fillText(t("axis_time"), pad.l + pw / 2, pad.t + ph + 20);

      // <30% Critical GSH danger band
      const y30 = yOf(CRITICAL_GSH_THRESHOLD_PCT);
      ctx.fillStyle = "rgba(225, 29, 72, 0.10)";
      ctx.fillRect(pad.l, y30, pw, pad.t + ph - y30);
      ctx.strokeStyle = "#e11d48";
      ctx.lineWidth = 1.4;
      ctx.setLineDash([5, 4]);
      ctx.beginPath();
      ctx.moveTo(pad.l, y30);
      ctx.lineTo(pad.l + pw, y30);
      ctx.stroke();
      ctx.setLineDash([]);

      // NAC infusion window band
      if (sim.params.nac_enabled) {
        const x1 = xOf(sim.params.nac_start_h);
        const x2 = xOf(Math.min(24, sim.params.nac_start_h + sim.params.nac_duration_h));
        ctx.fillStyle = "rgba(13, 148, 136, 0.13)";
        ctx.fillRect(x1, pad.t, Math.max(2, x2 - x1), ph);
        ctx.fillStyle = "#0f766e";
        ctx.font = "bold 10px sans-serif";
        ctx.textAlign = "left";
        ctx.fillText("NAC", x1 + 4, pad.t + 14);
      }

      // Curves: GSH (emerald), CNS Analgesia (violet), Toxicity Index (crimson)
      const seriesList = [
        { arr: sim.gsh_pct, color: "#10b981", width: 2.6, label: t("leg_gsh") },
        { arr: sim.analgesic_effect_pct, color: "#7c3aed", width: 2.1, label: t("leg_eff") },
        { arr: sim.hepatotoxicity_index_pct, color: "#e11d48", width: 2.2, label: t("leg_tox") }
      ];

      seriesList.forEach((s) => {
        ctx.strokeStyle = s.color;
        ctx.lineWidth = s.width;
        ctx.beginPath();
        sim.time_h.forEach((th, i) => {
          const x = xOf(th);
          const y = yOf(s.arr[i]);
          if (i === 0) ctx.moveTo(x, y);
          else ctx.lineTo(x, y);
        });
        ctx.stroke();
      });

      // Playhead
      const idx = Math.min(sim.time_h.length - 1, Math.max(0, Math.round(currentTimeH / sim.params.dt_h)));
      const hx = xOf(sim.time_h[idx]);
      ctx.strokeStyle = "#f59e0b";
      ctx.lineWidth = 1.6;
      ctx.beginPath();
      ctx.moveTo(hx, pad.t);
      ctx.lineTo(hx, pad.t + ph);
      ctx.stroke();

      ctx.fillStyle = "#10b981";
      ctx.beginPath();
      ctx.arc(hx, yOf(sim.gsh_pct[idx]), 4, 0, Math.PI * 2);
      ctx.fill();

      // Legend cleanly above plot area
      drawLegendRow(ctx, seriesList, pad.l, w - 8, 11);
    }

    function updateKPIsAndPathways() {
      if (!sim) return;
      const s = sim.summary;

      setKpiCard("#kpiCmax", `${s.cmax_mg_l.toFixed(1)} mg/L`, `Tmax = ${s.tmax_h.toFixed(2)} ${curLang === "uz" ? "s" : "h"}`);
      setKpiCard("#kpiHalfLife", `${s.effective_half_life_h.toFixed(2)} ${curLang === "uz" ? "s" : "h"}`, `Vd = ${(sim.params.vd_l_per_kg * sim.params.weight_kg).toFixed(1)} L`);
      setKpiCard("#kpiAuc", `${s.auc_0_t_mg_h_l.toFixed(1)} mg·h/L`, `10–20 mg/L: ${s.time_in_therapeutic_window_h.toFixed(1)} ${curLang === "uz" ? "s" : "h"}`);
      setKpiCard("#kpiEffect", `${s.peak_effect_pct.toFixed(1)}%`, `EC50 = ${sim.params.ec50_mg_l} mg/L`);
      setKpiCard("#kpiMinGsh", `${s.min_gsh_pct.toFixed(1)}%`, `<30%: ${s.time_below_30pct_gsh_h.toFixed(1)} ${curLang === "uz" ? "s" : "h"}`);
      setKpiCard("#kpiAdducts", `${s.final_adduct_umol.toFixed(0)} µmol`, `${t("injury_lbl")}: ${s.max_hepatotoxicity_index_pct.toFixed(1)}%`);

      const banner = $("#riskBanner");
      const clsMap = {
        SAFE: "risk-safe",
        CAUTION: "risk-caution",
        HEPATOTOXIC_RISK: "risk-hepatotoxic",
        SEVERE_HEPATOTOXICITY: "risk-severe"
      };
      banner.className = `risk-banner ${clsMap[s.risk_level] || "risk-safe"}`;
      $("#riskBadge").textContent = t(`risk_${s.risk_level}`);
      $("#riskSummaryText").textContent = t(`msg_${s.risk_level}`);

      const pf = s.pathway_fractions_pct;
      const setBar = (id, valId, pct) => {
        const el = $(id);
        const out = $(valId);
        if (el) el.style.width = `${Math.min(100, Math.max(0, pct)).toFixed(1)}%`;
        if (out) out.textContent = `${pct.toFixed(1)}%`;
      };
      setBar("#barGluc", "#barGlucVal", pf.glucuronidation);
      setBar("#barSulf", "#barSulfVal", pf.sulfation);
      setBar("#barCyp", "#barCypVal", pf.cyp2e1_napqi);
      setBar("#barRenal", "#barRenalVal", pf.renal);
    }

    function updateSnapshotAtTime() {
      if (!sim) return;
      const idx = Math.min(sim.time_h.length - 1, Math.max(0, Math.round(currentTimeH / sim.params.dt_h)));
      const th = sim.time_h[idx];
      const gut = sim.gut_mg[idx];
      const cPlasma = sim.plasma_mg_l[idx];
      const eff = sim.analgesic_effect_pct[idx];
      const gsh = sim.gsh_pct[idx];
      const napqi = sim.napqi_umol[idx];
      const adduct = sim.adduct_umol[idx];
      const tox = sim.hepatotoxicity_index_pct[idx];

      const rGluc = sim.pathway_rates_mg_h.glucuronidation[idx];
      const rSulf = sim.pathway_rates_mg_h.sulfation[idx];
      const rCyp = sim.pathway_rates_mg_h.cyp2e1_napqi[idx];
      const rRen = sim.pathway_rates_mg_h.renal[idx];
      const rHepTotal = rGluc + rSulf + rCyp;

      const hUnit = curLang === "uz" ? "s" : "h";
      $("#timeScrubber").value = th.toFixed(2);
      $("#currentTimeLabel").textContent = `t = ${th.toFixed(2)} ${hUnit}`;

      $("#snapGut").textContent = `${t("snap_gi")}: ${gut.toFixed(0)} mg`;
      $("#snapPlasma").textContent = `${t("snap_plasma")}: ${cPlasma.toFixed(1)} mg/L`;
      $("#snapEffect").textContent = `${t("snap_analgesia")}: ${eff.toFixed(0)}%`;
      $("#snapGsh").textContent = `${t("snap_gsh")}: ${gsh.toFixed(1)}%`;

      // Organism ADME SVG
      $("#svgOralVal").textContent = `${sim.params.dose_mg} mg × ${sim.params.n_doses}`;
      $("#svgGutVal").textContent = `${gut.toFixed(1)} mg`;
      $("#svgPlasmaVal").textContent = `${cPlasma.toFixed(2)} mg/L`;
      $("#svgVdVal").textContent = `Vd = ${(sim.params.vd_l_per_kg * sim.params.weight_kg).toFixed(1)} L`;
      $("#svgCnsVal").textContent = `${eff.toFixed(1)}% ${t("analgesia_lbl")}`;
      $("#svgLiverVal").textContent = `${rHepTotal.toFixed(1)} mg/h`;
      $("#svgRenalVal").textContent = `${rRen.toFixed(1)} mg/h`;

      $("#flowOral")?.classList.toggle("flow-active", gut > 5);
      $("#flowAbsorb")?.classList.toggle("flow-active", gut > 5);
      $("#flowHepatic")?.classList.toggle("flow-active", cPlasma > 0.2);
      $("#flowCns")?.classList.toggle("flow-active", cPlasma > 0.2);
      $("#flowRenal")?.classList.toggle("flow-active", cPlasma > 0.2);

      // Live Anatomical Organ Coloring
      const organLiver = $("#organLiver");
      if (organLiver) {
        const liverFill = gsh >= 60 ? "#14b8a6" : gsh >= 30 ? "#f59e0b" : "#e11d48";
        const liverStroke = gsh >= 60 ? "#0f766e" : gsh >= 30 ? "#b45309" : "#9f1239";
        organLiver.setAttribute("fill", liverFill);
        organLiver.setAttribute("stroke", liverStroke);
        organLiver.classList.toggle("danger-pulse", gsh < CRITICAL_GSH_THRESHOLD_PCT);
      }
      const organBrain = $("#organBrain");
      if (organBrain) {
        organBrain.setAttribute("fill-opacity", (0.25 + 0.70 * Math.min(1, eff / 100)).toFixed(2));
      }
      const organGut = $("#organGut");
      if (organGut) {
        const gutLoad = Math.min(1, gut / Math.max(250, sim.params.dose_mg));
        organGut.setAttribute("fill-opacity", (0.25 + 0.70 * gutLoad).toFixed(2));
      }

      // Hepatocyte SVG
      $("#svgGlucRate").textContent = `${rGluc.toFixed(1)} mg/h`;
      $("#svgSulfRate").textContent = `${rSulf.toFixed(1)} mg/h`;
      $("#svgSatBadge").textContent = cPlasma > KM_SULF ? t("sat_warn") : "";
      $("#svgNapqiVal").textContent = `${napqi.toFixed(1)} µmol (${(rCyp * NAPQI_UMOL_PER_MG).toFixed(0)} µmol/h)`;

      const tankH = Math.max(0, Math.min(140, 1.4 * gsh));
      const tankEl = $("#svgGshTankFill");
      if (tankEl) {
        tankEl.setAttribute("height", tankH.toFixed(1));
        tankEl.setAttribute("y", (40 + (140 - tankH)).toFixed(1));
        tankEl.setAttribute("fill", gsh >= 60 ? "#10b981" : gsh >= 30 ? "#f59e0b" : "#e11d48");
      }
      $("#svgGshPctText").textContent = `${gsh.toFixed(1)}%`;

      const nacActiveNow =
        sim.params.nac_enabled &&
        th >= sim.params.nac_start_h &&
        th <= sim.params.nac_start_h + sim.params.nac_duration_h;
      const nacNode = $("#svgNacNode");
      if (nacNode) nacNode.setAttribute("opacity", sim.params.nac_enabled ? "1" : "0.38");
      $("#svgNacText").textContent = !sim.params.nac_enabled
        ? t("nac_off")
        : nacActiveNow
        ? t("nac_on")
        : `${t("nac_wait")}${sim.params.nac_start_h}${curLang === "uz" ? "s" : "h"}`;

      $("#svgAdductVal").textContent = `${adduct.toFixed(0)} µmol`;
      $("#svgToxVal").textContent = `${t("injury_lbl")}: ${tox.toFixed(1)}%`;
      $("#nodeMito")?.classList.toggle("danger-pulse", gsh < CRITICAL_GSH_THRESHOLD_PCT);
    }

    function renderAll() {
      if (!sim) return;
      updateKPIsAndPathways();
      updateSnapshotAtTime();
      drawPKCanvas();
      drawPDCanvas();
    }

    // Bind Canvas Tooltips ONCE
    function bindTooltip(canvasSel, tooltipSel, getGeom, formatHtml) {
      const canvas = $(canvasSel);
      const tip = $(tooltipSel);
      if (!canvas || !tip) return;
      canvas.addEventListener("mousemove", (e) => {
        const g = getGeom();
        if (!sim || !g) return;
        const rect = canvas.getBoundingClientRect();
        const x = e.clientX - rect.left;
        const y = e.clientY - rect.top;
        const th = Math.max(0, Math.min(g.tEnd, ((x - g.pad.l) / g.pw) * g.tEnd));
        const idx = Math.min(sim.time_h.length - 1, Math.max(0, Math.round(th / sim.params.dt_h)));
        tip.innerHTML = formatHtml(idx);
        tip.style.left = `${Math.min(rect.width - 170, Math.max(8, x + 12))}px`;
        tip.style.top = `${Math.max(8, y - 28)}px`;
        tip.classList.remove("hidden");
      });
      canvas.addEventListener("mouseleave", () => tip.classList.add("hidden"));
    }

    bindTooltip(
      "#pkCanvas",
      "#pkTooltip",
      () => pkGeom,
      (idx) => {
        const rm = sim.rumack_150_mg_l[idx];
        return `<strong>t = ${sim.time_h[idx].toFixed(2)} h</strong><br>
          ${t("leg_plasma")}: ${sim.plasma_mg_l[idx].toFixed(2)} mg/L<br>
          ${t("leg_ce")}: ${sim.effect_site_mg_l[idx].toFixed(2)} mg/L${
          rm !== null ? `<br>Rumack-150: ${rm.toFixed(1)} mg/L` : ""
        }`;
      }
    );

    bindTooltip(
      "#pdGshCanvas",
      "#pdTooltip",
      () => pdGeom,
      (idx) =>
        `<strong>t = ${sim.time_h[idx].toFixed(2)} h</strong><br>
         GSH: ${sim.gsh_pct[idx].toFixed(1)}%<br>
         ${t("analgesia_lbl")}: ${sim.analgesic_effect_pct[idx].toFixed(1)}%<br>
         ${t("injury_lbl")}: ${sim.hepatotoxicity_index_pct[idx].toFixed(1)}%`
    );

    // Controls Wiring
    Object.values(inputs).forEach((el) => {
      if (!el) return;
      el.addEventListener("input", () => {
        if (el !== inputs.linearOverlay) {
          activePresetId = null;
          $$(".preset-btn").forEach((b) => b.classList.remove("active"));
          updatePresetDescription();
        }
        recomputeSimulation();
      });
    });

    function selectPreset(pid) {
      if (!CLINICAL_PRESETS[pid]) return;
      activePresetId = pid;
      $$(".preset-btn").forEach((b) => b.classList.toggle("active", b.dataset.preset === pid));
      writeParamsToUI(getPresetParams(pid));
      currentTimeH = pid === "delayed_nac_rescue" ? 16.5 : 4.5;
      updatePresetDescription();
      recomputeSimulation();
    }

    $$(".preset-btn[data-preset]").forEach((btn) => {
      btn.addEventListener("click", () => selectPreset(btn.dataset.preset));
    });

    $("#resetParamsBtn")?.addEventListener("click", () => selectPreset("therapeutic_standard"));

    $("#langToggleBtn")?.addEventListener("click", () => {
      curLang = curLang === "en" ? "uz" : "en";
      applyTranslations();
    });

    $("#timeScrubber")?.addEventListener("input", (e) => {
      currentTimeH = Number(e.target.value);
      updateSnapshotAtTime();
      drawPKCanvas();
      drawPDCanvas();
    });

    $("#rewindBtn")?.addEventListener("click", () => {
      currentTimeH = 0;
      updateSnapshotAtTime();
      drawPKCanvas();
      drawPDCanvas();
    });

    function stepAnimation(ts) {
      if (!playing) return;
      if (lastFrameTs !== null) {
        const dtRealSec = (ts - lastFrameTs) / 1000;
        currentTimeH = Math.min(24, currentTimeH + dtRealSec * 3.5);
      }
      lastFrameTs = ts;
      updateSnapshotAtTime();
      drawPKCanvas();
      drawPDCanvas();
      if (currentTimeH >= 24) {
        playing = false;
        lastFrameTs = null;
        $("#playPauseBtn").textContent = "▶";
      } else {
        requestAnimationFrame(stepAnimation);
      }
    }

    $("#playPauseBtn")?.addEventListener("click", () => {
      playing = !playing;
      if (playing && currentTimeH >= 23.95) currentTimeH = 0;
      lastFrameTs = null;
      $("#playPauseBtn").textContent = playing ? "⏸" : "▶";
      if (playing) requestAnimationFrame(stepAnimation);
    });

    $("#exportJsonBtn")?.addEventListener("click", () => {
      if (!sim) return;
      const report = {
        simulator: "Paracetamol Multi-Scale PK/PD & Hepatocyte GSH-NAPQI Simulator",
        author: "Ma'ripov Aziz Maxsud o'g'li (Tashkent Pharmaceutical Institute)",
        exported_at: new Date().toISOString(),
        language: curLang,
        preset: activePresetId || "custom",
        params: sim.params,
        summary: sim.summary
      };
      const blob = new Blob([JSON.stringify(report, null, 2)], { type: "application/json" });
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = `paracetamol_pkpd_${activePresetId || "custom"}.json`;
      a.click();
      URL.revokeObjectURL(url);
    });

    $("#printReportBtn")?.addEventListener("click", () => window.print());
    let resizeRaf = null;
    const scheduleCanvasRedraw = () => {
      if (resizeRaf) cancelAnimationFrame(resizeRaf);
      resizeRaf = requestAnimationFrame(() => {
        drawPKCanvas();
        drawPDCanvas();
        resizeRaf = null;
      });
    };
    window.addEventListener("resize", scheduleCanvasRedraw);
    if (typeof ResizeObserver !== "undefined") {
      const ro = new ResizeObserver(scheduleCanvasRedraw);
      $$(".canvas-wrap").forEach((el) => ro.observe(el));
    }

    // Boot
    selectPreset("therapeutic_standard");
    applyTranslations();
  })();
}
