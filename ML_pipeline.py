import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import glob
import gzip
import shutil
import re
import os
import sys
from collections import Counter
from scipy.stats import rankdata, wilcoxon, t as t_dist

# ---------------------------------------------------------
# IMPORT SCIKIT-LEARN & SHAP TOOLS
# ---------------------------------------------------------
print("\n🔍 Running GBM ML Pipeline v1.3.1 (Deduplicated TCGA + Leak-Free LODO + External Serum) from:", sys.executable, "\n")
try:
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.svm import SVC
    from sklearn.feature_selection import RFE
    from sklearn.preprocessing import StandardScaler
    from sklearn.model_selection import StratifiedKFold
    from sklearn.metrics import roc_curve, auc, confusion_matrix, accuracy_score
    import shap
except ImportError:
    print("\n❌ CRITICAL ERROR: Library not found. Please run: pip install scikit-learn shap pandas numpy matplotlib scipy")
    exit()

# ==============================================================================
# CONFIGURATION & RELATIVE PATHS (GITHUB-READY)
# ==============================================================================
script_dir = os.path.dirname(os.path.abspath(__file__))
MASTER_FILE = os.path.join(script_dir, "MASTER_GBM_DATASET.csv")
TISSUE_MASTER_FILE = os.path.join(script_dir, "MASTER_GBM_TISSUE_DATASET.csv")
SERUM_EXTERNAL_FILE = os.path.join(script_dir, "EXTERNAL_SERUM_GSE93850.csv")
OUTPUT_DIR = os.path.join(script_dir, "ML_Outputs")
os.makedirs(OUTPUT_DIR, exist_ok=True)

NUM_TOP_FEATURES = 4
ITERATIONS = 10  # Number of balanced random undersampling iterations
FINAL_PANEL = ['hsa-miR-769-3p', 'hsa-miR-485-3p', 'hsa-miR-137', 'hsa-miR-765']

# External serum dataset identifier (excluded from tissue discovery/CV/LODO)
SERUM_DATASET_NAME = "GSE93850"

# Network degree centrality (C_degree) weights for target genes
TOPOLOGY_DICT = {
    'hsa-miR-137': 6.543,
    'hsa-miR-485-3p': 3.727,
    'hsa-miR-765': 3.771,
    'hsa-miR-769-3p': 2.273
}

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================
def find_file_recursive(root_dir, filename_pattern):
    """Find a file recursively under root_dir (no hardcoded paths)."""
    matches = sorted(glob.glob(os.path.join(root_dir, "**", filename_pattern), recursive=True))
    return matches[0] if matches else None


def assign_lodo_group(dataset_name):
    """Group GSE91014 and TCGA RNA-seq into one LODO fold to prevent consortium leakage."""
    ds_upper = str(dataset_name).upper()
    if "GSE91014" in ds_upper or "TCGA" in ds_upper:
        return "TCGA_Combined"
    return dataset_name


def deduplicate_gse91014_vs_tcga(df_tissue, root_dir):
    """
    1. Locate GSE91014_series_matrix.txt (extracting from .txt.gz if needed).
    2. Locate TCGA_RNAseq MetaData.csv.
    3. Match GSE91014 Sample_IDs (GSM, TCGA barcode, or Agilent array title) to 12-char TCGA patient IDs.
    4. Remove all GSE91014 rows whose patient already exists in TCGA_RNAseq.
    """
    print("==========================================================================")
    print("🧹 DEDUPLICATING OVERLAPPING PATIENTS (GSE91014 vs. TCGA_RNAseq)")
    print("==========================================================================")

    # 1. Locate / extract GSE91014_series_matrix.txt
    gse_txt_path = find_file_recursive(root_dir, "GSE91014_series_matrix.txt")
    if gse_txt_path is None:
        gse_gz_path = find_file_recursive(root_dir, "GSE91014_series_matrix.txt.gz")
        if gse_gz_path is None:
            print("❌ ERROR: Could not find GSE91014_series_matrix.txt or .txt.gz anywhere in project folder!")
            return df_tissue
        gse_txt_path = gse_gz_path[:-3]  # remove .gz
        print(f"📦 Extracting {os.path.relpath(gse_gz_path, root_dir)}...")
        with gzip.open(gse_gz_path, "rb") as f_in, open(gse_txt_path, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)
        print(f"✅ Extracted to {os.path.relpath(gse_txt_path, root_dir)}")
    else:
        print(f"📄 Using {os.path.relpath(gse_txt_path, root_dir)}")

    # 2. Locate MetaData.csv (preferring one inside a TCGA folder)
    meta_matches = sorted(glob.glob(os.path.join(root_dir, "**", "MetaData.csv"), recursive=True))
    tcga_meta_path = next((m for m in meta_matches if "TCGA" in m.upper()), meta_matches[0] if meta_matches else None)
    if tcga_meta_path is None:
        print("❌ ERROR: Could not find MetaData.csv anywhere in project folder!")
        return df_tissue
    print(f"📄 Using {os.path.relpath(tcga_meta_path, root_dir)}")

    # 3. Load TCGA RNA-seq 12-char patient IDs
    tcga_meta = pd.read_csv(tcga_meta_path)
    tcga_barcodes = tcga_meta["selected_sample"].astype(str).str.replace(".", "-", regex=False)
    tcga_rnaseq_patients = set(tcga_barcodes.str[:12])
    print(f"🧬 TCGA RNA-seq unique patients loaded: {len(tcga_rnaseq_patients)}")

    # 4. Parse GSE91014_series_matrix.txt
    gse_gsm, gse_titles, gse_sample_names = None, None, None
    with open(gse_txt_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gse_gsm = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                gse_titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if any("sample_name:" in v for v in vals):
                    gse_sample_names = [v.replace("sample_name:", "").strip() for v in vals]

    if not (gse_gsm and gse_sample_names):
        print("❌ ERROR: Could not parse GSM/TCGA barcodes from GSE91014_series_matrix.txt!")
        return df_tissue

    # Build lookup maps for GSM, TCGA barcode, and Agilent array ID (without 'topal-00039: ')
    gsm_to_patient = {}
    array_to_patient = {}
    for idx, (gsm, sname) in enumerate(zip(gse_gsm, gse_sample_names)):
        patient_id = sname[:12]
        gsm_to_patient[gsm.upper()] = patient_id
        if gse_titles and idx < len(gse_titles):
            raw_title = gse_titles[idx]
            clean_title = raw_title.split(":", 1)[-1].strip()  # strips 'topal-00039: '
            array_to_patient[raw_title] = patient_id
            array_to_patient[clean_title] = patient_id

    # 5. Match every GSE91014 row in df_tissue to its 12-char TCGA patient ID
    is_gse91014 = df_tissue["Dataset"].str.upper().str.contains("GSE91014")
    before_gse = int(is_gse91014.sum())
    before_gse_norm = int((is_gse91014 & (df_tissue["Target"] == 0)).sum())
    before_gse_gbm = int((is_gse91014 & (df_tissue["Target"] == 1)).sum())

    def extract_patient_id(sample_id_str):
        sid = str(sample_id_str).strip()
        sid_clean = sid.replace(".", "-")

        # Case A: Direct TCGA barcode anywhere in Sample_ID
        m_tcga = re.search(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", sid_clean, flags=re.IGNORECASE)
        if m_tcga:
            return m_tcga.group(0).upper()

        # Case B: GSM accession anywhere in Sample_ID (e.g., GSM2419239 or GSM2419239_US4510...txt)
        m_gsm = re.search(r"GSM\d+", sid, flags=re.IGNORECASE)
        if m_gsm:
            return gsm_to_patient.get(m_gsm.group(0).upper())

        # Case C: Agilent array title (strip file extensions like .txt, .gz)
        sid_no_ext = re.sub(r"\.(txt|csv|tsv|gz)$", "", sid, flags=re.IGNORECASE)
        sid_no_ext = re.sub(r"\.(txt|csv|tsv)$", "", sid_no_ext, flags=re.IGNORECASE)
        if sid_no_ext in array_to_patient:
            return array_to_patient[sid_no_ext]

        # Case D: Substring match against Agilent array IDs
        for arr_key, pat in array_to_patient.items():
            if arr_key in sid:
                return pat
        return None

    overlap_mask = pd.Series(False, index=df_tissue.index)
    matched_count = 0
    for idx in df_tissue[is_gse91014].index:
        pat_id = extract_patient_id(df_tissue.at[idx, "Sample_ID"])
        if pat_id is not None:
            matched_count += 1
            if pat_id in tcga_rnaseq_patients:
                overlap_mask.at[idx] = True

    n_removed_total = int(overlap_mask.sum())
    n_removed_norm = int((overlap_mask & (df_tissue["Target"] == 0)).sum())
    n_removed_gbm = int((overlap_mask & (df_tissue["Target"] == 1)).sum())

    print(f"🔎 GSE91014 before deduplication : {before_gse} samples (Normal={before_gse_norm}, GBM={before_gse_gbm})")
    print(f"🔗 GSE91014 IDs mapped to TCGA   : {matched_count} / {before_gse}")
    print(f"🗑️  Removed overlapping samples   : {n_removed_total} samples (Normal={n_removed_norm}, GBM={n_removed_gbm})")
    print(f"✅ GSE91014 after deduplication  : {before_gse - n_removed_total} unique samples retained")

    if n_removed_total == 0:
        sample_examples = df_tissue.loc[is_gse91014, "Sample_ID"].head(5).tolist()
        print(f"⚠️  WARNING: 0 overlapping samples removed! First 5 GSE91014 Sample_IDs: {sample_examples}")
    print()

    return df_tissue[~overlap_mask].copy().reset_index(drop=True)


def bootstrap_auc_ci(y_true, y_score, n_bootstraps=1000, seed=42):
    """Compute 95% bootstrap confidence interval for ROC-AUC."""
    rng = np.random.RandomState(seed)
    y_true = np.asarray(y_true)
    y_score = np.asarray(y_score)
    bootstrapped_aucs = []

    for _ in range(n_bootstraps):
        indices = rng.randint(0, len(y_true), len(y_true))
        if len(np.unique(y_true[indices])) < 2:
            continue
        fpr_b, tpr_b, _ = roc_curve(y_true[indices], y_score[indices])
        bootstrapped_aucs.append(auc(fpr_b, tpr_b))

    if not bootstrapped_aucs:
        return np.nan, np.nan
    return np.percentile(bootstrapped_aucs, 2.5), np.percentile(bootstrapped_aucs, 97.5)


def run_feature_selection(X_train, y_train):
    """Nested consensus + topologically-weighted feature selection."""
    scaler = StandardScaler()
    X_train_scaled = scaler.fit_transform(X_train)

    # 1. Random Forest Rank
    rf_fs = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
    rf_fs.fit(X_train, y_train)
    rf_ranks = rankdata(-rf_fs.feature_importances_)

    # 2. LASSO Rank
    lasso = LogisticRegression(penalty='l1', solver='liblinear', random_state=42, max_iter=1000)
    lasso.fit(X_train_scaled, y_train)
    lasso_ranks = rankdata(-np.abs(lasso.coef_[0]))

    # 3. SVM-RFE Rank
    svm = SVC(kernel='linear', random_state=42)
    rfe = RFE(estimator=svm, n_features_to_select=1, step=0.1)
    rfe.fit(X_train_scaled, y_train)
    svm_ranks = rfe.ranking_

    # Consensus & Topologically Weighted Ranks
    base_consensus_rank = (rf_ranks + lasso_ranks + svm_ranks) / 3.0
    features = X_train.columns
    topo_weights = np.array([TOPOLOGY_DICT.get(f, 1.0) for f in features])
    weighted_scores = base_consensus_rank / topo_weights

    return {
        'RF_Alone': features[np.argsort(rf_ranks)[:NUM_TOP_FEATURES]],
        'LASSO_Alone': features[np.argsort(lasso_ranks)[:NUM_TOP_FEATURES]],
        'SVM_Alone': features[np.argsort(svm_ranks)[:NUM_TOP_FEATURES]],
        'Consensus_Unweighted': features[np.argsort(base_consensus_rank)[:NUM_TOP_FEATURES]],
        'Consensus_Weighted': features[np.argsort(weighted_scores)[:NUM_TOP_FEATURES]]
    }


# ==============================================================================
# PART 1: RECURSIVE MERGE, SPLIT & TCGA DEDUPLICATION
# ==============================================================================
print("==========================================================================")
print("📂 PART 1: MERGING DATASETS & SEPARATING TISSUE VS. SERUM")
print("==========================================================================")

search_pattern = os.path.join(script_dir, "**", "*_ML_Ready.csv")
all_files = sorted(glob.glob(search_pattern, recursive=True))

if not all_files:
    print("\n❌ NO *_ML_Ready.csv FILES FOUND!")
    print("Ensure you have run the R scripts for all 7 datasets first.")
    exit()

print(f"✅ Found {len(all_files)} dataset(s):")
dataframes = []

for filename in all_files:
    rel_path = os.path.relpath(filename, script_dir)
    dataset_name = os.path.basename(os.path.dirname(filename))
    if not dataset_name or dataset_name == os.path.basename(script_dir):
        dataset_name = os.path.basename(filename).replace("_ML_Ready.csv", "")

    print(f"   - {rel_path}  [Dataset: {dataset_name}]")
    df_temp = pd.read_csv(filename)
    df_temp['Sample_ID'] = df_temp['Sample_ID'].astype(str)
    df_temp['Dataset'] = dataset_name
    dataframes.append(df_temp)

print("\n🔄 Merging datasets (Inner Join for universally detected miRNAs)...")
df_all = pd.concat(dataframes, axis=0, join='inner', ignore_index=True)

cols = [c for c in df_all.columns if c not in ['Sample_ID', 'Dataset', 'Target']]
df_all = df_all[['Sample_ID', 'Dataset'] + cols + ['Target']]
df_all = df_all.sample(frac=1, random_state=42).reset_index(drop=True)
df_all.to_csv(MASTER_FILE, index=False)

# Separate External Serum Cohort (GSE93850) from Tissue Discovery Pool
is_serum = df_all['Dataset'].str.upper().str.contains(SERUM_DATASET_NAME.upper())
df_serum = df_all[is_serum].copy().reset_index(drop=True)
df = df_all[~is_serum].copy().reset_index(drop=True)

# Deduplicate overlapping TCGA patients between GSE91014 and TCGA_RNAseq
df = deduplicate_gse91014_vs_tcga(df, script_dir)

# Assign LODO_Group (combines deduplicated GSE91014 + TCGA_RNAseq into 'TCGA_Combined')
df['LODO_Group'] = df['Dataset'].apply(assign_lodo_group)

df.to_csv(TISSUE_MASTER_FILE, index=False)
df_serum.to_csv(SERUM_EXTERNAL_FILE, index=False)

print(f"🎉 Full Master saved to    : {os.path.relpath(MASTER_FILE, script_dir)}")
print(f"🎉 Tissue Pool saved to    : {os.path.relpath(TISSUE_MASTER_FILE, script_dir)}")
print(f"🎉 External Serum saved to : {os.path.relpath(SERUM_EXTERNAL_FILE, script_dir)}")
print(f"📊 Tissue Pool (Dedup) : {df.shape[0]} samples | {df['Dataset'].nunique()} datasets -> {df['LODO_Group'].nunique()} LODO groups | 🧬 Common miRNAs: {len(cols)}")
print(f"🩸 External Serum      : {df_serum.shape[0]} samples (Dataset: {SERUM_DATASET_NAME})\n")

print("📁 Tissue LODO Group Breakdown (After Deduplication):")
for grp, sub in df.groupby('LODO_Group'):
    ds_list = sorted(sub['Dataset'].unique())
    n_norm = int((sub['Target'] == 0).sum())
    n_gbm = int((sub['Target'] == 1).sum())
    print(f"   - {grp:<15}: n={len(sub):<4} (Normal={n_norm:<2}, GBM={n_gbm:<3}) | Source(s): {ds_list}")
print()

if len(cols) < 5:
    print("⚠️  WARNING: Very few common miRNAs found. Check miRNA naming conventions.")

# ==============================================================================
# PART 2: INTERNAL 5-FOLD CV & ABLATION STUDY (DEDUPLICATED TISSUE POOL)
# ==============================================================================
print("==========================================================================")
print("⚙️  PART 2: INTERNAL 5-FOLD CV & ABLATION STUDY (DEDUPLICATED TISSUE POOL)")
print("==========================================================================")

df_normal = df[df['Target'] == 0]
df_tumor = df[df['Target'] == 1]
num_normal = len(df_normal)
print(f"📊 Tissue Pool: {num_normal} Normal samples, {len(df_tumor)} Tumor samples.")

ablation_metrics = {
    name: {'acc': [], 'sens': [], 'spec': [], 'auc': [], 'selected': []}
    for name in ['RF_Alone', 'LASSO_Alone', 'SVM_Alone', 'Consensus_Unweighted', 'Consensus_Weighted']
}

drop_meta_cols = ['Sample_ID', 'Dataset', 'LODO_Group', 'Target']

for i in range(ITERATIONS):
    print(f"   Running Internal CV Iteration {i+1}/{ITERATIONS}...")
    df_tumor_sampled = df_tumor.sample(n=num_normal, random_state=42 + i)
    df_balanced = pd.concat([df_normal, df_tumor_sampled]).sample(frac=1, random_state=42 + i).reset_index(drop=True)

    X_bal = df_balanced.drop(columns=drop_meta_cols)
    y_bal = df_balanced['Target']

    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42 + i)

    for train_idx, test_idx in cv.split(X_bal, y_bal):
        X_train, X_test = X_bal.iloc[train_idx], X_bal.iloc[test_idx]
        y_train, y_test = y_bal.iloc[train_idx], y_bal.iloc[test_idx]

        panels = run_feature_selection(X_train, y_train)

        for model_name, selected_features in panels.items():
            ablation_metrics[model_name]['selected'].extend(selected_features)

            eval_model = RandomForestClassifier(n_estimators=100, random_state=42)
            eval_model.fit(X_train[selected_features], y_train)
            y_proba = eval_model.predict_proba(X_test[selected_features])[:, 1]

            if len(np.unique(y_test)) > 1:
                fpr, tpr, thresholds = roc_curve(y_test, y_proba)
                optimal_threshold = thresholds[np.argmax(tpr - fpr)]
                roc_auc = auc(fpr, tpr)
            else:
                optimal_threshold = 0.5
                roc_auc = 0.5

            y_pred = (y_proba >= optimal_threshold).astype(int)
            tn, fp, fn, tp = confusion_matrix(y_test, y_pred, labels=[0, 1]).ravel()

            ablation_metrics[model_name]['acc'].append(accuracy_score(y_test, y_pred))
            ablation_metrics[model_name]['sens'].append(tp / (tp + fn) if (tp + fn) > 0 else 0)
            ablation_metrics[model_name]['spec'].append(tn / (tn + fp) if (tn + fp) > 0 else 0)
            ablation_metrics[model_name]['auc'].append(roc_auc)

# ------------------------------------------------------------------------------
# STATISTICAL REPORTING: 95% CIs & PAIRED SIGNIFICANCE TESTS
# ------------------------------------------------------------------------------
def nadeau_bengio_ttest(scores_a, scores_b, n_splits=5):
    """Nadeau & Bengio (2003) corrected resampled t-test for repeated k-fold CV."""
    diffs = np.asarray(scores_a) - np.asarray(scores_b)
    n = len(diffs)
    mean_diff = np.mean(diffs)
    var_diff = np.var(diffs, ddof=1)
    if var_diff == 0:
        return 0.0, 1.0
    se_corr = np.sqrt((1.0 / n + 1.0 / (n_splits - 1)) * var_diff)
    t_stat = mean_diff / se_corr
    p_val = 2.0 * (1.0 - t_dist.cdf(np.abs(t_stat), df=n - 1))
    return t_stat, p_val


def mean_sd_ci(vals, scale=1.0):
    """Return Mean, SD, and 95% t-interval CI across the 50 CV folds."""
    arr = np.asarray(vals) * scale
    m = np.mean(arr)
    sd = np.std(arr, ddof=1)
    se = sd / np.sqrt(len(arr))
    ci_half = t_dist.ppf(0.975, df=len(arr) - 1) * se
    return m, sd, m - ci_half, m + ci_half


ref_model = 'Consensus_Weighted'
ref_aucs = ablation_metrics[ref_model]['auc']
ablation_rows = []

for model_name, metrics in ablation_metrics.items():
    auc_m, auc_sd, auc_lo, auc_hi = mean_sd_ci(metrics['auc'], scale=1.0)
    acc_m, acc_sd, acc_lo, acc_hi = mean_sd_ci(metrics['acc'], scale=100.0)
    sen_m, sen_sd, sen_lo, sen_hi = mean_sd_ci(metrics['sens'], scale=100.0)
    spc_m, spc_sd, spc_lo, spc_hi = mean_sd_ci(metrics['spec'], scale=100.0)

    if model_name == ref_model:
        p_nb_str = "Reference"
        p_wilcox_str = "Reference"
    else:
        _, p_nb = nadeau_bengio_ttest(ref_aucs, metrics['auc'], n_splits=5)
        try:
            _, p_wilcox = wilcoxon(ref_aucs, metrics['auc'])
        except ValueError:
            p_wilcox = 1.0
        p_nb_str = f"{p_nb:.4f}"
        p_wilcox_str = f"{p_wilcox:.4f}"

    ablation_rows.append({
        'Model_Configuration': model_name,
        'AUC_Mean_SD': f"{auc_m:.4f} ± {auc_sd:.4f}",
        'AUC_95_CI': f"[{auc_lo:.4f}, {auc_hi:.4f}]",
        'Accuracy_%_Mean_SD': f"{acc_m:.2f} ± {acc_sd:.2f}",
        'Sensitivity_%_Mean_SD': f"{sen_m:.2f} ± {sen_sd:.2f}",
        'Specificity_%_Mean_SD': f"{spc_m:.2f} ± {spc_sd:.2f}",
        'P_val_NadeauBengio_vs_Weighted': p_nb_str,
        'P_val_Wilcoxon_vs_Weighted': p_wilcox_str
    })

ablation_df = pd.DataFrame(ablation_rows)
ablation_csv_path = os.path.join(script_dir, "Ablation_Study_Results.csv")
ablation_df.to_csv(ablation_csv_path, index=False)

print("\n📊 ABLATION STUDY RESULTS (Deduplicated Tissue Pool - Internal 10x5-Fold CV):")
print(ablation_df.to_string(index=False))
print(f"\n✅ Saved Ablation Study table to: {os.path.relpath(ablation_csv_path, script_dir)}")

top_overall = Counter(ablation_metrics['Consensus_Weighted']['selected']).most_common(10)
print("\n🏆 TOP STABLE miRNA BIOMARKERS (Topologically Weighted Consensus - Tissue Pool):")
for miRNA, count in top_overall:
    print(f"   - {miRNA}: Selected {count} times")

# ==============================================================================
# PART 3: LEAK-FREE LEAVE-ONE-DATASET-OUT (LODO) VALIDATION (5 TISSUE GROUPS)
# ==============================================================================
print("\n==========================================================================")
print("🌍 PART 3: LEAK-FREE TISSUE LODO VALIDATION (DEDUPLICATED TCGA_Combined)")
print("==========================================================================")

lodo_groups = sorted(df['LODO_Group'].unique())
total_samples_tissue = len(df)
lodo_summary = []
tcga_subcohort_summary = []
pooled_y_true = []
pooled_y_proba = []

plt.close('all')
fig_lodo, ax_lodo = plt.subplots(figsize=(9, 7))

for test_grp in lodo_groups:
    train_df = df[df['LODO_Group'] != test_grp]
    test_df = df[df['LODO_Group'] == test_grp]

    X_test_lodo = test_df.drop(columns=drop_meta_cols)
    y_test_lodo = test_df['Target'].values

    train_norm = train_df[train_df['Target'] == 0]
    train_tum = train_df[train_df['Target'] == 1]
    n_bal = min(len(train_norm), len(train_tum))

    proba_iterations = []
    iter_accs, iter_sens, iter_specs = [], [], []

    for it in range(ITERATIONS):
        tr_n_samp = train_norm.sample(n=n_bal, random_state=42 + it)
        tr_t_samp = train_tum.sample(n=n_bal, random_state=42 + it)
        tr_bal = pd.concat([tr_n_samp, tr_t_samp]).sample(frac=1, random_state=42 + it)

        X_tr = tr_bal.drop(columns=drop_meta_cols)
        y_tr = tr_bal['Target']

        # Nested feature selection strictly on the non-held-out tissue groups
        panels = run_feature_selection(X_tr, y_tr)
        selected_feats = panels['Consensus_Weighted']

        clf = RandomForestClassifier(n_estimators=100, random_state=42 + it)
        clf.fit(X_tr[selected_feats], y_tr)

        y_proba = clf.predict_proba(X_test_lodo[selected_feats])[:, 1]
        proba_iterations.append(y_proba)

        # Strict 0.5 threshold (no test-set threshold tuning)
        y_pred = (y_proba >= 0.5).astype(int)
        tn, fp, fn, tp = confusion_matrix(y_test_lodo, y_pred, labels=[0, 1]).ravel()

        iter_accs.append(accuracy_score(y_test_lodo, y_pred))
        iter_sens.append(tp / (tp + fn) if (tp + fn) > 0 else np.nan)
        iter_specs.append(tn / (tn + fp) if (tn + fp) > 0 else np.nan)

    # Ensemble out-of-fold probability for this held-out group
    mean_y_proba = np.mean(proba_iterations, axis=0)
    pooled_y_true.extend(y_test_lodo)
    pooled_y_proba.extend(mean_y_proba)

    if len(np.unique(y_test_lodo)) > 1:
        fpr_ds, tpr_ds, _ = roc_curve(y_test_lodo, mean_y_proba)
        ds_auc = auc(fpr_ds, tpr_ds)
        ci_low, ci_high = bootstrap_auc_ci(y_test_lodo, mean_y_proba)
        ax_lodo.plot(fpr_ds, tpr_ds, lw=1.6, alpha=0.8,
                     label=f"{test_grp} (n={len(y_test_lodo)}, AUC={ds_auc:.3f})")
    else:
        ds_auc, ci_low, ci_high = np.nan, np.nan, np.nan

    ds_weight = (len(y_test_lodo) / total_samples_tissue) * 100

    lodo_summary.append({
        'Held_Out_Group': test_grp,
        'N_Total': len(y_test_lodo),
        'Weight_%': round(ds_weight, 2),
        'N_Normal': int(np.sum(y_test_lodo == 0)),
        'N_GBM': int(np.sum(y_test_lodo == 1)),
        'AUC': round(ds_auc, 4) if not np.isnan(ds_auc) else np.nan,
        'AUC_95_CI': f"[{ci_low:.3f}, {ci_high:.3f}]" if not np.isnan(ci_low) else "N/A",
        'Accuracy_%': round(np.nanmean(iter_accs) * 100, 2),
        'Sensitivity_%': round(np.nanmean(iter_sens) * 100, 2),
        'Specificity_%': round(np.nanmean(iter_specs) * 100, 2)
    })

    # Leak-free breakdown of deduplicated GSE91014 vs TCGA_RNAseq when held out together
    if test_grp == "TCGA_Combined":
        for sub_ds in sorted(test_df['Dataset'].unique()):
            sub_mask = (test_df['Dataset'].values == sub_ds)
            sub_y = y_test_lodo[sub_mask]
            sub_p = mean_y_proba[sub_mask]
            if len(np.unique(sub_y)) > 1:
                f_s, t_s, _ = roc_curve(sub_y, sub_p)
                s_auc = auc(f_s, t_s)
                s_lo, s_hi = bootstrap_auc_ci(sub_y, sub_p)
                s_pred = (sub_p >= 0.5).astype(int)
                tcga_subcohort_summary.append({
                    'TCGA_Subcohort': sub_ds,
                    'N_Total': len(sub_y),
                    'N_Normal': int(np.sum(sub_y == 0)),
                    'N_GBM': int(np.sum(sub_y == 1)),
                    'LeakFree_AUC': round(s_auc, 4),
                    'AUC_95_CI': f"[{s_lo:.3f}, {s_hi:.3f}]",
                    'Accuracy_%': round(accuracy_score(sub_y, s_pred) * 100, 2)
                })

# Pooled LODO Metrics (Tissue Pool)
pooled_y_true = np.array(pooled_y_true)
pooled_y_proba = np.array(pooled_y_proba)
fpr_pooled, tpr_pooled, _ = roc_curve(pooled_y_true, pooled_y_proba)
pooled_auc = auc(fpr_pooled, tpr_pooled)
p_ci_low, p_ci_high = bootstrap_auc_ci(pooled_y_true, pooled_y_proba)

pooled_y_pred = (pooled_y_proba >= 0.5).astype(int)
tn_p, fp_p, fn_p, tp_p = confusion_matrix(pooled_y_true, pooled_y_pred, labels=[0, 1]).ravel()
pooled_acc = accuracy_score(pooled_y_true, pooled_y_pred) * 100
pooled_sens = (tp_p / (tp_p + fn_p)) * 100
pooled_spec = (tn_p / (tn_p + fp_p)) * 100

lodo_df = pd.DataFrame(lodo_summary)
valid_lodo = lodo_df.dropna(subset=['AUC'])
weighted_mean_auc = np.average(valid_lodo['AUC'], weights=valid_lodo['N_Total'])

pooled_row = pd.DataFrame([{
    'Held_Out_Group': 'POOLED_LODO_TISSUE',
    'N_Total': len(pooled_y_true),
    'Weight_%': 100.00,
    'N_Normal': int(np.sum(pooled_y_true == 0)),
    'N_GBM': int(np.sum(pooled_y_true == 1)),
    'AUC': round(pooled_auc, 4),
    'AUC_95_CI': f"[{p_ci_low:.3f}, {p_ci_high:.3f}]",
    'Accuracy_%': round(pooled_acc, 2),
    'Sensitivity_%': round(pooled_sens, 2),
    'Specificity_%': round(pooled_spec, 2)
}])
lodo_df_export = pd.concat([lodo_df, pooled_row], ignore_index=True)

lodo_csv_path = os.path.join(script_dir, "LODO_Validation_Results.csv")
lodo_df_export.to_csv(lodo_csv_path, index=False)

print(lodo_df_export.to_string(index=False))
print("-" * 98)
print(f"📌 UNWEIGHTED MEAN LODO AUC : {lodo_df['AUC'].mean():.4f} ± {lodo_df['AUC'].std():.4f}")
print(f"📌 WEIGHTED MEAN LODO AUC   : {weighted_mean_auc:.4f}")
print(f"📌 POOLED LODO AUC (95% CI) : {pooled_auc:.4f} [{p_ci_low:.3f}, {p_ci_high:.3f}]")
print(f"✅ Saved LODO results table to: {os.path.relpath(lodo_csv_path, script_dir)}")

if tcga_subcohort_summary:
    print("\n🔎 Leak-Free TCGA Sub-Cohort Breakdown (Trained ONLY on 4 Non-TCGA GEO Tissue Datasets):")
    print(pd.DataFrame(tcga_subcohort_summary).to_string(index=False))

# Finalize LODO ROC Plot
ax_lodo.plot([0, 1], [0, 1], linestyle="--", lw=1.5, color="black", alpha=0.6, label="Chance (AUC = 0.500)")
ax_lodo.plot(fpr_pooled, tpr_pooled, color="navy", lw=3.2,
             label=f"Pooled Tissue LODO ROC (AUC = {pooled_auc:.3f}, 95% CI: {p_ci_low:.3f}-{p_ci_high:.3f})")

ax_lodo.set_xlim([-0.05, 1.05])
ax_lodo.set_ylim([-0.05, 1.05])
ax_lodo.set_xlabel("False Positive Rate (1 - Specificity)", fontsize=12, fontweight='bold')
ax_lodo.set_ylabel("True Positive Rate (Sensitivity)", fontsize=12, fontweight='bold')
ax_lodo.set_title("Leave-One-Dataset-Out (LODO) & Pooled Tissue Validation ROC Curves", fontsize=13, fontweight='bold', pad=15)
ax_lodo.legend(loc="lower right", fontsize=8.5)
plt.tight_layout()

plt.savefig(os.path.join(OUTPUT_DIR, "LODO_ROC_Curves.png"), dpi=600, bbox_inches='tight')
plt.savefig(os.path.join(OUTPUT_DIR, "LODO_ROC_Curves.svg"), bbox_inches='tight')
plt.close()
print("✅ Saved LODO_ROC_Curves.png & .svg")

# ==============================================================================
# PART 4: EXPLAINABLE AI (SHAP) & HIGH-DEFINITION INTERNAL ROC (TISSUE POOL)
# ==============================================================================
print("\n==========================================================================")
print("🧠 PART 4: SHAP EXPLAINABILITY & HIGH-DEFINITION ROC (TISSUE POOL)")
print("==========================================================================")

df_tumor_shap = df_tumor.sample(n=num_normal, random_state=42)
df_balanced_shap = pd.concat([df_normal, df_tumor_shap]).sample(frac=1, random_state=42).reset_index(drop=True)

X_final = df_balanced_shap[FINAL_PANEL]
y_final = df_balanced_shap['Target']

final_model = RandomForestClassifier(n_estimators=100, random_state=42)
final_model.fit(X_final, y_final)

explainer = shap.TreeExplainer(final_model)
shap_values = explainer.shap_values(X_final)

if isinstance(shap_values, list):
    shap_values_gbm = shap_values[1]
elif isinstance(shap_values, np.ndarray) and shap_values.ndim == 3:
    shap_values_gbm = shap_values[:, :, 1]
else:
    shap_values_gbm = shap_values

# SHAP Summary Plot
plt.close('all')
plt.figure(figsize=(9, 4.5))
shap.summary_plot(shap_values_gbm, X_final, show=False)
plt.title("SHAP Summary Plot: Directional Impact on GBM Prediction (Tissue Pool)", fontsize=12, fontweight='bold', pad=15)
plt.tight_layout()
plt.savefig(os.path.join(OUTPUT_DIR, "SHAP_Summary_Plot.png"), dpi=300, bbox_inches='tight')
plt.savefig(os.path.join(OUTPUT_DIR, "SHAP_Summary_Plot.svg"), bbox_inches='tight')
plt.close()
print("✅ Saved SHAP_Summary_Plot.png & .svg")

# SHAP Dependence Plots
for feature_name in FINAL_PANEL:
    plt.close('all')
    fig, ax = plt.subplots(figsize=(7, 5))
    shap.dependence_plot(feature_name, shap_values_gbm, X_final, interaction_index=None, ax=ax, show=False)
    plt.title(f"SHAP Feature Dependence: {feature_name}", fontsize=12, fontweight='bold', pad=15)
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, f"SHAP_Dependence_{feature_name}.png"), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(OUTPUT_DIR, f"SHAP_Dependence_{feature_name}.svg"), bbox_inches='tight')
    plt.close()
    print(f"✅ Saved SHAP_Dependence_{feature_name}.png & .svg")

# High-Definition Internal 5-Fold ROC Curve (Tissue Pool)
cv_roc = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
classifier_roc = RandomForestClassifier(n_estimators=100, random_state=42)

tprs, aucs = [], []
mean_fpr = np.linspace(0, 1, 100)

plt.close('all')
fig, ax = plt.subplots(figsize=(8, 6))

for i, (train_idx, test_idx) in enumerate(cv_roc.split(X_final, y_final)):
    classifier_roc.fit(X_final.iloc[train_idx], y_final.iloc[train_idx])
    y_proba_roc = classifier_roc.predict_proba(X_final.iloc[test_idx])[:, 1]

    fpr_fold, tpr_fold, _ = roc_curve(y_final.iloc[test_idx], y_proba_roc)
    roc_auc_fold = auc(fpr_fold, tpr_fold)
    aucs.append(roc_auc_fold)
    ax.plot(fpr_fold, tpr_fold, lw=1, alpha=0.3, label=f"ROC fold {i+1} (AUC = {roc_auc_fold:.3f})")

    interp_tpr = np.interp(mean_fpr, fpr_fold, tpr_fold)
    interp_tpr[0] = 0.0
    tprs.append(interp_tpr)

ax.plot([0, 1], [0, 1], linestyle="--", lw=2, color="red", label="Chance (AUC = 0.500)", alpha=0.8)
mean_tpr = np.mean(tprs, axis=0)
mean_tpr[-1] = 1.0
mean_auc = auc(mean_fpr, mean_tpr)
std_auc = np.std(aucs)

ax.plot(mean_fpr, mean_tpr, color="blue", label=f"Mean ROC (AUC = {mean_auc:.4f} ± {std_auc:.3f})", lw=2.5, alpha=0.8)
std_tpr = np.std(tprs, axis=0)
ax.fill_between(mean_fpr, np.maximum(mean_tpr - std_tpr, 0), np.minimum(mean_tpr + std_tpr, 1),
                color="grey", alpha=0.2, label=r"$\pm$ 1 std. dev.")

ax.set_xlim([-0.05, 1.05])
ax.set_ylim([-0.05, 1.05])
ax.set_xlabel("False Positive Rate (1 - Specificity)", fontsize=12, fontweight='bold')
ax.set_ylabel("True Positive Rate (Sensitivity)", fontsize=12, fontweight='bold')
ax.set_title("High-Definition ROC Curve: Topologically-Weighted 4-miRNA Panel (Tissue)", fontsize=13, fontweight='bold', pad=15)
ax.legend(loc="lower right", fontsize=10)

plt.tight_layout()
plt.savefig(os.path.join(OUTPUT_DIR, "High_Def_ROC_Curve.png"), dpi=600, bbox_inches='tight')
plt.savefig(os.path.join(OUTPUT_DIR, "High_Def_ROC_Curve.svg"), bbox_inches='tight')
plt.close()
print("✅ Saved High_Def_ROC_Curve.png & .svg")

# ==============================================================================
# PART 5: INDEPENDENT EXTERNAL SERUM VALIDATION (GSE93850)
# ==============================================================================
print("\n==========================================================================")
print(f"🩸 PART 5: INDEPENDENT EXTERNAL SERUM VALIDATION ({SERUM_DATASET_NAME})")
print("==========================================================================")

if df_serum.empty:
    print(f"⚠️  WARNING: External serum dataset ({SERUM_DATASET_NAME}) not found. Skipping Part 5.")
else:
    X_serum = df_serum[FINAL_PANEL]
    y_serum = df_serum['Target'].values

    serum_proba_iterations = []
    for it in range(ITERATIONS):
        tr_t_samp = df_tumor.sample(n=num_normal, random_state=42 + it)
        tr_bal = pd.concat([df_normal, tr_t_samp]).sample(frac=1, random_state=42 + it)

        clf_ext = RandomForestClassifier(n_estimators=100, random_state=42 + it)
        clf_ext.fit(tr_bal[FINAL_PANEL], tr_bal['Target'])

        y_proba_ext = clf_ext.predict_proba(X_serum)[:, 1]
        serum_proba_iterations.append(y_proba_ext)

    mean_serum_proba = np.mean(serum_proba_iterations, axis=0)
    fpr_s, tpr_s, _ = roc_curve(y_serum, mean_serum_proba)
    serum_auc = auc(fpr_s, tpr_s)
    s_ci_low, s_ci_high = bootstrap_auc_ci(y_serum, mean_serum_proba)

    y_pred_serum = (mean_serum_proba >= 0.5).astype(int)
    tn_s, fp_s, fn_s, tp_s = confusion_matrix(y_serum, y_pred_serum, labels=[0, 1]).ravel()
    serum_acc = accuracy_score(y_serum, y_pred_serum) * 100
    serum_sens = (tp_s / (tp_s + fn_s)) * 100 if (tp_s + fn_s) > 0 else np.nan
    serum_spec = (tn_s / (tn_s + fp_s)) * 100 if (tn_s + fp_s) > 0 else np.nan

    serum_res_df = pd.DataFrame([{
        'External_Cohort': SERUM_DATASET_NAME,
        'Biofluid_Type': 'Serum',
        'N_Total': len(y_serum),
        'N_Normal': int(np.sum(y_serum == 0)),
        'N_GBM': int(np.sum(y_serum == 1)),
        'AUC': round(serum_auc, 4),
        'AUC_95_CI': f"[{s_ci_low:.3f}, {s_ci_high:.3f}]",
        'Accuracy_%': round(serum_acc, 2),
        'Sensitivity_%': round(serum_sens, 2),
        'Specificity_%': round(serum_spec, 2)
    }])

    serum_csv_path = os.path.join(script_dir, f"External_Serum_Validation_{SERUM_DATASET_NAME}.csv")
    serum_res_df.to_csv(serum_csv_path, index=False)
    print(serum_res_df.to_string(index=False))
    print(f"✅ Saved External Serum Validation results to: {os.path.relpath(serum_csv_path, script_dir)}")

    # Plot External Serum ROC Curve
    plt.close('all')
    fig, ax = plt.subplots(figsize=(7.5, 6))
    ax.plot([0, 1], [0, 1], linestyle="--", lw=1.8, color="gray", label="Chance (AUC = 0.500)")
    ax.plot(fpr_s, tpr_s, color="crimson", lw=2.8,
            label=f"{SERUM_DATASET_NAME} Serum (AUC = {serum_auc:.3f}, 95% CI: {s_ci_low:.3f}-{s_ci_high:.3f})")
    ax.set_xlim([-0.05, 1.05])
    ax.set_ylim([-0.05, 1.05])
    ax.set_xlabel("False Positive Rate (1 - Specificity)", fontsize=12, fontweight='bold')
    ax.set_ylabel("True Positive Rate (Sensitivity)", fontsize=12, fontweight='bold')
    ax.set_title(f"Independent External Serum Validation ({SERUM_DATASET_NAME}): 4-miRNA Panel", fontsize=12.5, fontweight='bold', pad=15)
    ax.legend(loc="lower right", fontsize=10)
    plt.tight_layout()

    plt.savefig(os.path.join(OUTPUT_DIR, f"External_Serum_ROC_{SERUM_DATASET_NAME}.png"), dpi=600, bbox_inches='tight')
    plt.savefig(os.path.join(OUTPUT_DIR, f"External_Serum_ROC_{SERUM_DATASET_NAME}.svg"), bbox_inches='tight')
    plt.close()
    print(f"✅ Saved External_Serum_ROC_{SERUM_DATASET_NAME}.png & .svg")

print("\n🎉 Complete Pipeline v1.3.1 Execution Finished!")