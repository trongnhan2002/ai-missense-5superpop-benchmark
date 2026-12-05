********************************************************************************
* ĐỀ TÀI   : Đánh giá độ đồng thuận và tỷ lệ dương tính giả đa chủng tộc của
*            AlphaMissense, ESM1b và REVEL trên biến thể sai nghĩa lành tính phổ biến
* NHIỆM VỤ : Chạy bộ kiểm định thống kê
*            - Phần 1: Chi-square 5x2 (8 phép) + Fisher khuyết điểm (32 phép) + BH-FDR
*            - Phần 2: FPR mặc định (3 lát cắt BA1) + 48 phép Fisher + OR + BH-FDR
*            - Phần 3: FPR ClinGen SVI PP3 (10 bậc) + % giảm FPR + 80 phép Fisher + BH-FDR
*            - Phần 4: Fleiss' κ (K=3), Spearman ρ, Cohen's κ & 6 mẫu xung đột
********************************************************************************

version 17.0
clear all
set more off
set linesize 140
capture set excelxlsxlargefile on

* Tùy chọn: đổi thành 1 nếu muốn in thêm các bảng chéo 5x2 chi tiết từng ô
global SHOW_RAW_5X2 0

global DATA_DIR "D:\Anti\Mô HÌnh AI\Thống Kê"
global OUT_DIR  "${DATA_DIR}\Stata_Results"

qui cd "${DATA_DIR}"
capture mkdir "${OUT_DIR}"

capture log close
qui log using "${OUT_DIR}\Stata_All_Tests_Audit_Log.log", replace text

display as result _dup(118) "="
display as result "  BAO CAO KIEM DINH THONG KE STATA - 5 SIEU QUAN THE DOC LAP (AFR, AMR, EAS, EUR, SAS)"
display as result "  Thu muc du lieu: ${DATA_DIR}"
display as result "  Thu muc xuat   : ${OUT_DIR}"
display as result _dup(118) "="

quietly {

    *===========================================================================
    * 0. NẠP DỮ LIỆU BA1 (DÙNG CHUNG CHO PHẦN 1, 2, 3)
    *===========================================================================
    noisily display _newline as text "[1/4] Dang nap du lieu BA1 & Buoc 3 de chay Kiem dinh khuyet diem so..."

    tempfile master_ba1
    local first = 1
    foreach s in BA1_AFR BA1_AMR BA1_EAS BA1_EUR BA1_SAS {
        import excel using "Step4_Data_Common_Benign_BA1_5Superpop.xlsx", sheet("`s'") firstrow clear
        keep Superpopulation_Group AlphaMissense_Score ESM1b_Score REVEL_Score ClinVar_Simple_Class
        capture destring AlphaMissense_Score ESM1b_Score REVEL_Score, replace force
        if `first' == 1 {
            save `master_ba1', replace
            local first = 0
        }
        else {
            append using `master_ba1'
            save `master_ba1', replace
        }
    }
    use `master_ba1', clear
    count
    local n_ba1_tot = r(N)

    *===========================================================================
    * PHẦN 1: CHI-SQUARE TOÀN CỤC 5x2 (8 PHÉP) & FISHER KHUYẾT ĐIỂM (32 PHÉP)
    *===========================================================================
    tempfile res_mchi res_mpair
    postfile pf_mchi str10 Scope str16 Model ///
        double(AFR AMR EAS EUR SAS Chi2 P_Val E_Min) using `res_mchi', replace
    postfile pf_mpair str10 Scope str16 Model str4 Pop ///
        long(N_Pop Miss_Pop N_EUR Miss_EUR) ///
        double(Miss_Pct EUR_Pct OR CI_Lo CI_Hi P_Fish) byte HA using `res_mpair', replace

    local miss_vars  "miss_am miss_esm1b miss_revel miss_cc3"
    local miss_names "AlphaMissense ESM1b REVEL CompleteCase_3AI"
    local pops5      "AFR AMR EAS EUR SAS"
    local non_eur    "AFR AMR EAS SAS"

    *--- 1A. Tập BA1 (AF > 5%) ---
    use `master_ba1', clear
    gen byte miss_am    = missing(AlphaMissense_Score)
    gen byte miss_esm1b = missing(ESM1b_Score)
    gen byte miss_revel = missing(REVEL_Score)
    gen byte miss_cc3   = (miss_am == 1 | miss_esm1b == 1 | miss_revel == 1)

    forvalues k = 1/4 {
        local mv : word `k' of `miss_vars'
        local mn : word `k' of `miss_names'
        foreach sp of local pops5 {
            count if Superpopulation_Group == "`sp'"
            local n_`sp' = r(N)
            count if Superpopulation_Group == "`sp'" & `mv' == 1
            local m_`sp' = r(N)
            local c_`sp' = `n_`sp'' - `m_`sp''
            local pct_`sp' = (`m_`sp'' / `n_`sp'') * 100
        }
        local tot_m = `m_AFR' + `m_AMR' + `m_EAS' + `m_EUR' + `m_SAS'
        local tot_n = `n_AFR' + `n_AMR' + `n_EAS' + `n_EUR' + `n_SAS'
        if `tot_m' == 0 | `tot_m' == `tot_n' {
            local chi2_v = 0
            local p_v    = 1.0
            local e_min  = 0
        }
        else {
            if ${SHOW_RAW_5X2} == 1 {
                noisily display _newline "--- [BA1] Bang 5x2: `mn' ---"
                noisily tabulate Superpopulation_Group `mv', chi2 expected cchi2 row
            }
            else {
                tabulate Superpopulation_Group `mv', chi2
            }
            local chi2_v = r(chi2)
            local p_v    = r(p)
            local e_min  = min(`n_AFR', `n_AMR', `n_EAS', `n_EUR', `n_SAS') * min(`tot_m', `tot_n' - `tot_m') / `tot_n'
        }
        post pf_mchi ("BA1_AF>5%") ("`mn'") ///
            (`pct_AFR') (`pct_AMR') (`pct_EAS') (`pct_EUR') (`pct_SAS') (`chi2_v') (`p_v') (`e_min')

        foreach tgt of local non_eur {
            local a = `m_`tgt''
            local b = `m_EUR'
            local c = `c_`tgt''
            local d = `c_EUR'
            if (`a' + `b' == 0) | (`c' + `d' == 0) {
                local pf = 1.0
                local orv = .
                local lov = .
                local hiv = .
                local ha = 0
            }
            else {
                tabi `a' `b' \ `c' `d', exact
                local pf = r(p_exact)
                local aa = `a'
                local bb = `b'
                local cc = `c'
                local dd = `d'
                local ha = 0
                if min(`aa', `bb', `cc', `dd') == 0 {
                    local aa = `aa' + 0.5
                    local bb = `bb' + 0.5
                    local cc = `cc' + 0.5
                    local dd = `dd' + 0.5
                    local ha = 1
                }
                local orv = (`aa' * `dd') / (`bb' * `cc')
                local se  = sqrt(1/`aa' + 1/`bb' + 1/`cc' + 1/`dd')
                local lov = exp(ln(`orv') - 1.96 * `se')
                local hiv = exp(ln(`orv') + 1.96 * `se')
            }
            post pf_mpair ("BA1_AF>5%") ("`mn'") ("`tgt'") ///
                (`n_`tgt'') (`a') (`n_EUR') (`b') ///
                (`pct_`tgt'') (`pct_EUR') (`orv') (`lov') (`hiv') (`pf') (`ha')
        }
    }

    *--- 1B. Tập All Polymorphic (AC > 0) từ Bước 3 ---
    tempfile master_s3
    local first3 = 1
    foreach s in Scored_Part1_chr1_chr10 Scored_Part2_chr11_chrX {
        import excel using "Step3_Data_Missense_Scored_Master.xlsx", sheet("`s'") firstrow clear
        keep AlphaMissense_Score ESM1b_Score REVEL_Score AC_AFR AC_AMR AC_EAS AC_EUR AC_SAS
        capture destring AlphaMissense_Score ESM1b_Score REVEL_Score AC_AFR AC_AMR AC_EAS AC_EUR AC_SAS, replace force
        if `first3' == 1 {
            save `master_s3', replace
            local first3 = 0
        }
        else {
            append using `master_s3'
            save `master_s3', replace
        }
    }
    use `master_s3', clear
    count
    local n_s3_tot = r(N)

    gen byte miss_am    = missing(AlphaMissense_Score)
    gen byte miss_esm1b = missing(ESM1b_Score)
    gen byte miss_revel = missing(REVEL_Score)
    gen byte miss_cc3   = (miss_am == 1 | miss_esm1b == 1 | miss_revel == 1)

    forvalues k = 1/4 {
        local mv : word `k' of `miss_vars'
        local mn : word `k' of `miss_names'
        foreach sp of local pops5 {
            count if AC_`sp' > 0 & !missing(AC_`sp')
            local n_`sp' = r(N)
            count if AC_`sp' > 0 & !missing(AC_`sp') & `mv' == 1
            local m_`sp' = r(N)
            local c_`sp' = `n_`sp'' - `m_`sp''
            local pct_`sp' = (`m_`sp'' / `n_`sp'') * 100
        }
        local tot_m = `m_AFR' + `m_AMR' + `m_EAS' + `m_EUR' + `m_SAS'
        local tot_n = `n_AFR' + `n_AMR' + `n_EAS' + `n_EUR' + `n_SAS'
        if `tot_m' == 0 | `tot_m' == `tot_n' {
            local chi2_v = 0
            local p_v    = 1.0
            local e_min  = 0
        }
        else {
            if ${SHOW_RAW_5X2} == 1 {
                noisily display _newline "--- [All_Poly] Bang 5x2 (1=AFR..5=SAS): `mn' ---"
                noisily tabi `c_AFR' `m_AFR' \ `c_AMR' `m_AMR' \ `c_EAS' `m_EAS' \ `c_EUR' `m_EUR' \ `c_SAS' `m_SAS', chi2 expected cchi2 row
            }
            else {
                tabi `c_AFR' `m_AFR' \ `c_AMR' `m_AMR' \ `c_EAS' `m_EAS' \ `c_EUR' `m_EUR' \ `c_SAS' `m_SAS', chi2
            }
            local chi2_v = r(chi2)
            local p_v    = r(p)
            local e_min  = min(`n_AFR', `n_AMR', `n_EAS', `n_EUR', `n_SAS') * min(`tot_m', `tot_n' - `tot_m') / `tot_n'
        }
        post pf_mchi ("All_AC>0") ("`mn'") ///
            (`pct_AFR') (`pct_AMR') (`pct_EAS') (`pct_EUR') (`pct_SAS') (`chi2_v') (`p_v') (`e_min')

        foreach tgt of local non_eur {
            local a = `m_`tgt''
            local b = `m_EUR'
            local c = `c_`tgt''
            local d = `c_EUR'
            if (`a' + `b' == 0) | (`c' + `d' == 0) {
                local pf = 1.0
                local orv = .
                local lov = .
                local hiv = .
                local ha = 0
            }
            else {
                tabi `a' `b' \ `c' `d', exact
                local pf = r(p_exact)
                local aa = `a'
                local bb = `b'
                local cc = `c'
                local dd = `d'
                local ha = 0
                if min(`aa', `bb', `cc', `dd') == 0 {
                    local aa = `aa' + 0.5
                    local bb = `bb' + 0.5
                    local cc = `cc' + 0.5
                    local dd = `dd' + 0.5
                    local ha = 1
                }
                local orv = (`aa' * `dd') / (`bb' * `cc')
                local se  = sqrt(1/`aa' + 1/`bb' + 1/`cc' + 1/`dd')
                local lov = exp(ln(`orv') - 1.96 * `se')
                local hiv = exp(ln(`orv') + 1.96 * `se')
            }
            post pf_mpair ("All_AC>0") ("`mn'") ("`tgt'") ///
                (`n_`tgt'') (`a') (`n_EUR') (`b') ///
                (`pct_`tgt'') (`pct_EUR') (`orv') (`lov') (`hiv') (`pf') (`ha')
        }
    }
    postclose pf_mchi
    postclose pf_mpair

    * BH-FDR & xuất Bảng 1 (Chi-square 8 phép)
    use `res_mchi', clear
    gen byte _so = cond(Scope == "All_AC>0", 1, 2)
    gen byte _mo = cond(Model == "AlphaMissense", 1, cond(Model == "ESM1b", 2, cond(Model == "REVEL", 3, 4)))
    sort _so _mo
    drop _so _mo
    gen long _ord = _n
    sort P_Val _ord
    local m = _N
    gen double FDR_BH = min(1, P_Val * `m' / _n)
    forvalues i = `=`m'-1'(-1)1 {
        replace FDR_BH = min(FDR_BH[`i'], FDR_BH[`i'+1]) in `i'
    }
    gen str3 Sig = cond(FDR_BH < 0.05, "YES", "NO")
    sort _ord
    drop _ord
    format AFR AMR EAS EUR SAS %6.2f
    format Chi2 %8.4f
    format P_Val FDR_BH %10.3g
    format E_Min %8.1f
    export excel using "${OUT_DIR}\Stata_KQ1_Missingness_ChiSquare_Fisher.xlsx", ///
        sheet("ChiSquare_Global_8Tests") firstrow(variables) replace

    noisily display _newline as result "BANG 1. KIEM DINH CHI-SQUARE TOAN CUC 5x2 VE TY LE KHUYET DIEM SO (%) + BH-FDR"
    noisily display as text "        (Da nap: All_AC>0 = `n_s3_tot' bien the sai nghia | BA1_AF>5% = `n_ba1_tot' luot)"
    noisily list Scope Model AFR AMR EAS EUR SAS Chi2 P_Val FDR_BH E_Min Sig, noobs sepby(Scope) abbreviate(16)

    * BH-FDR & xuất Fisher khuyết điểm 32 phép
    use `res_mpair', clear
    gen long _ord = _n
    sort P_Fish _ord
    local m = _N
    gen double FDR_BH = min(1, P_Fish * `m' / _n)
    forvalues i = `=`m'-1'(-1)1 {
        replace FDR_BH = min(FDR_BH[`i'], FDR_BH[`i'+1]) in `i'
    }
    gen str3 Sig = cond(FDR_BH < 0.05, "YES", "NO")
    sort _ord
    drop _ord
    format Miss_Pct EUR_Pct %6.2f
    format OR CI_Lo CI_Hi P_Fish FDR_BH %8.4f
    count if Scope == "BA1_AF>5%" & Sig == "YES"
    local n_mp_ba1_sig = r(N)
    count if Scope == "All_AC>0" & Sig == "YES"
    local n_mp_all_sig = r(N)
    export excel using "${OUT_DIR}\Stata_KQ1_Missingness_ChiSquare_Fisher.xlsx", ///
        sheet("Fisher_Pairwise_32Tests") firstrow(variables) sheetreplace
    noisily display as text "  -> Fisher khuyet diem tung cap (vs EUR, 32 phep): BA1 co `n_mp_ba1_sig'/16 dat FDR<0.05 | All_AC>0 co `n_mp_all_sig'/16 dat FDR<0.05 (chi tiet trong Excel KQ1)."

    *===========================================================================
    * PHẦN 2: MỤC TIÊU 1 - NGƯỠNG MẶC ĐỊNH (TABLE 2A & 48 PHÉP FISHER TABLE 2C)
    *===========================================================================
    noisily display _newline as text "[2/4] Dang chay 48 phep Fisher nguong mac dinh tren 3 lat cat BA1..."

    use `master_ba1', clear
    gen byte is_cc3    = (!missing(AlphaMissense_Score) & !missing(ESM1b_Score) & !missing(REVEL_Score))
    gen byte is_unseen = (ClinVar_Simple_Class == "Not_in_ClinVar")
    gen byte fp_am     = (AlphaMissense_Score >= 0.564 - 1e-9) if !missing(AlphaMissense_Score)
    gen byte fp_esm    = (ESM1b_Score <= -7.5 + 1e-9)          if !missing(ESM1b_Score)
    gen byte fp_rev50  = (REVEL_Score >= 0.50 - 1e-9)          if !missing(REVEL_Score)
    gen byte fp_rev75  = (REVEL_Score >= 0.75 - 1e-9)          if !missing(REVEL_Score)

    tempfile res_def_mat res_def_fish
    postfile pf_dm str14 Cohort str16 Rule double(AFR AMR EAS EUR SAS) using `res_def_mat', replace
    postfile pf_df str14 Cohort str16 Rule str4 Pop long(N_Pop FP_Pop N_EUR FP_EUR) ///
        double(FPR_Pop FPR_EUR Diff OR CI_Lo CI_Hi P_Fish) byte HA using `res_def_fish', replace

    foreach coh in BA1_Full BA1_CC BA1_Unseen {
        if "`coh'" == "BA1_Full"   local cond "1 == 1"
        if "`coh'" == "BA1_CC"     local cond "is_cc3 == 1"
        if "`coh'" == "BA1_Unseen" local cond "is_unseen == 1"

        forvalues k = 1/4 {
            if `k' == 1 {
                local rv "fp_am"
                local rl "AM >= 0.564"
            }
            if `k' == 2 {
                local rv "fp_esm"
                local rl "ESM1b <= -7.5"
            }
            if `k' == 3 {
                local rv "fp_rev50"
                local rl "REVEL >= 0.50"
            }
            if `k' == 4 {
                local rv "fp_rev75"
                local rl "REVEL >= 0.75"
            }

            foreach sp of local pops5 {
                count if `cond' & Superpopulation_Group == "`sp'" & !missing(`rv')
                local n_`sp' = r(N)
                count if `cond' & Superpopulation_Group == "`sp'" & `rv' == 1
                local fp_`sp' = r(N)
                local tn_`sp' = `n_`sp'' - `fp_`sp''
                local fpr_`sp' = (`fp_`sp'' / `n_`sp'') * 100
            }
            post pf_dm ("`coh'") ("`rl'") (`fpr_AFR') (`fpr_AMR') (`fpr_EAS') (`fpr_EUR') (`fpr_SAS')

            foreach tgt of local non_eur {
                local a = `fp_`tgt''
                local b = `fp_EUR'
                local c = `tn_`tgt''
                local d = `tn_EUR'
                local diff = `fpr_`tgt'' - `fpr_EUR'
                tabi `a' `b' \ `c' `d', exact
                local pf = r(p_exact)
                local aa = `a'
                local bb = `b'
                local cc = `c'
                local dd = `d'
                local ha = 0
                if min(`aa', `bb', `cc', `dd') == 0 {
                    local aa = `aa' + 0.5
                    local bb = `bb' + 0.5
                    local cc = `cc' + 0.5
                    local dd = `dd' + 0.5
                    local ha = 1
                }
                local orv = (`aa' * `dd') / (`bb' * `cc')
                local se  = sqrt(1/`aa' + 1/`bb' + 1/`cc' + 1/`dd')
                local lov = exp(ln(`orv') - 1.96 * `se')
                local hiv = exp(ln(`orv') + 1.96 * `se')
                post pf_df ("`coh'") ("`rl'") ("`tgt'") ///
                    (`n_`tgt'') (`a') (`n_EUR') (`b') ///
                    (`fpr_`tgt'') (`fpr_EUR') (`diff') (`orv') (`lov') (`hiv') (`pf') (`ha')
            }
        }
    }
    postclose pf_dm
    postclose pf_df

    use `res_def_mat', clear
    format AFR AMR EAS EUR SAS %6.3f
    export excel using "${OUT_DIR}\Stata_KQ2_FPR_Fisher_48Tests_Default.xlsx", ///
        sheet("Table2A_FPR_Matrix") firstrow(variables) replace

    noisily display _newline as result "BANG 2A. MA TRAN TY LE DUONG TINH GIA FPR (%) O NGUONG MAC DINH TREN 3 LAT CAT BA1"
    noisily list Cohort Rule AFR AMR EAS EUR SAS, noobs sepby(Cohort) abbreviate(16)

    use `res_def_fish', clear
    gen long _ord = _n
    sort P_Fish _ord
    local m = _N
    gen double FDR_BH = min(1, P_Fish * `m' / _n)
    forvalues i = `=`m'-1'(-1)1 {
        replace FDR_BH = min(FDR_BH[`i'], FDR_BH[`i'+1]) in `i'
    }
    gen str3 Sig = cond(FDR_BH < 0.05, "YES", "NO")
    sort _ord
    drop _ord
    format FPR_Pop FPR_EUR Diff %7.3f
    format OR CI_Lo CI_Hi P_Fish FDR_BH %8.4f
    count if Sig == "YES"
    local n_def_sig = r(N)
    sum P_Fish, meanonly
    local min_def_p = string(r(min), "%6.4f")
    export excel using "${OUT_DIR}\Stata_KQ2_FPR_Fisher_48Tests_Default.xlsx", ///
        sheet("Table2C_Fisher_48Tests") firstrow(variables) sheetreplace

    noisily display _newline as result "BANG 2C. KIEM DINH FISHER 2 PHIA & CRUDE OR TREN BA1_CC (16/48 PHEP, REF = EUR)"
    noisily list Rule Pop FPR_Pop FPR_EUR Diff OR CI_Lo CI_Hi P_Fish FDR_BH Sig if Cohort == "BA1_CC", ///
        noobs sepby(Rule) abbreviate(14)
    noisily display as text "  -> Tong hop ca 48 phep mac dinh (3 lat cat BA1): `n_def_sig'/48 dat FDR<0.05 | p danh nghia nho nhat = `min_def_p'."

    *===========================================================================
    * PHẦN 3: MỤC TIÊU 1 - CLINGEN SVI PP3 (TABLE 2B & 80 PHÉP FISHER)
    *===========================================================================
    noisily display _newline as text "[3/4] Dang chay 10 nguong ClinGen SVI PP3 & 80 phep Fisher..."

    use `master_ba1', clear
    gen byte is_cc3     = (!missing(AlphaMissense_Score) & !missing(ESM1b_Score) & !missing(REVEL_Score))
    gen byte base_am    = (AlphaMissense_Score >= 0.564 - 1e-9) if !missing(AlphaMissense_Score)
    gen byte base_esm   = (ESM1b_Score <= -7.5 + 1e-9)          if !missing(ESM1b_Score)
    gen byte base_rev   = (REVEL_Score >= 0.50 - 1e-9)          if !missing(REVEL_Score)
    gen byte cg_am_sup  = (AlphaMissense_Score >= 0.792 - 1e-9) if !missing(AlphaMissense_Score)
    gen byte cg_am_mod  = (AlphaMissense_Score >= 0.906 - 1e-9) if !missing(AlphaMissense_Score)
    gen byte cg_am_str  = (AlphaMissense_Score >= 0.972 - 1e-9) if !missing(AlphaMissense_Score)
    gen byte cg_am_vstr = (AlphaMissense_Score >= 0.990 - 1e-9) if !missing(AlphaMissense_Score)
    gen byte cg_esm_sup = (ESM1b_Score <= -10.7 + 1e-9)         if !missing(ESM1b_Score)
    gen byte cg_esm_mod = (ESM1b_Score <= -12.2 + 1e-9)         if !missing(ESM1b_Score)
    gen byte cg_esm_str = (ESM1b_Score <= -14.0 + 1e-9)         if !missing(ESM1b_Score)
    gen byte cg_rev_sup = (REVEL_Score >= 0.644 - 1e-9)         if !missing(REVEL_Score)
    gen byte cg_rev_mod = (REVEL_Score >= 0.773 - 1e-9)         if !missing(REVEL_Score)
    gen byte cg_rev_str = (REVEL_Score >= 0.932 - 1e-9)         if !missing(REVEL_Score)

    foreach sp of local pops5 {
        count if is_cc3 == 1 & Superpopulation_Group == "`sp'"
        local nn = r(N)
        foreach bt in am esm rev {
            count if is_cc3 == 1 & Superpopulation_Group == "`sp'" & base_`bt' == 1
            local bf_`bt'_`sp' = (r(N) / `nn') * 100
        }
    }

    tempfile res_cgm res_cgf
    postfile pf_cgm str14 Tool str16 Level str15 Cutoff double(AFR AMR EAS EUR SAS Red_Pct) using `res_cgm', replace
    postfile pf_cgf str10 Cohort str14 Tool str16 Level str15 Cutoff str4 Pop ///
        long(N_Pop FP_Pop N_EUR FP_EUR) double(FPR_Pop FPR_EUR Diff OR CI_Lo CI_Hi P_Fish) byte HA using `res_cgf', replace

    local cg_vars   "cg_am_sup cg_am_mod cg_am_str cg_am_vstr cg_esm_sup cg_esm_mod cg_esm_str cg_rev_sup cg_rev_mod cg_rev_str"
    local cg_tools  "AlphaMissense AlphaMissense AlphaMissense AlphaMissense ESM1b ESM1b ESM1b REVEL REVEL REVEL"
    local cg_base   "am am am am esm esm esm rev rev rev"
    local cg_levels "PP3_Supporting+ PP3_Moderate+ PP3_Strong+ PP3_VeryStrong PP3_Supporting+ PP3_Moderate+ PP3_Strong PP3_Supporting+ PP3_Moderate+ PP3_Strong"

    forvalues k = 1/10 {
        local cv : word `k' of `cg_vars'
        local tl : word `k' of `cg_tools'
        local bt : word `k' of `cg_base'
        local lv : word `k' of `cg_levels'
        if `k' == 1  local cut "AM >= 0.792"
        if `k' == 2  local cut "AM >= 0.906"
        if `k' == 3  local cut "AM >= 0.972"
        if `k' == 4  local cut "AM >= 0.990"
        if `k' == 5  local cut "ESM1b <= -10.7"
        if `k' == 6  local cut "ESM1b <= -12.2"
        if `k' == 7  local cut "ESM1b <= -14.0"
        if `k' == 8  local cut "REVEL >= 0.644"
        if `k' == 9  local cut "REVEL >= 0.773"
        if `k' == 10 local cut "REVEL >= 0.932"

        local s_red = 0
        foreach sp of local pops5 {
            count if is_cc3 == 1 & Superpopulation_Group == "`sp'"
            local nn = r(N)
            count if is_cc3 == 1 & Superpopulation_Group == "`sp'" & `cv' == 1
            local fpr_`sp' = (r(N) / `nn') * 100
            local s_red = `s_red' + (`bf_`bt'_`sp'' - `fpr_`sp'') / `bf_`bt'_`sp'' * 100
        }
        post pf_cgm ("`tl'") ("`lv'") ("`cut'") ///
            (`fpr_AFR') (`fpr_AMR') (`fpr_EAS') (`fpr_EUR') (`fpr_SAS') (`s_red' / 5)

        foreach coh in BA1_CC BA1_Full {
            if "`coh'" == "BA1_CC"   local cond "is_cc3 == 1"
            if "`coh'" == "BA1_Full" local cond "1 == 1"
            count if `cond' & Superpopulation_Group == "EUR" & !missing(`cv')
            local n_r = r(N)
            count if `cond' & Superpopulation_Group == "EUR" & `cv' == 1
            local b   = r(N)
            local d   = `n_r' - `b'
            local fpr_r = (`b' / `n_r') * 100
            foreach tgt of local non_eur {
                count if `cond' & Superpopulation_Group == "`tgt'" & !missing(`cv')
                local n_t = r(N)
                count if `cond' & Superpopulation_Group == "`tgt'" & `cv' == 1
                local a   = r(N)
                local c   = `n_t' - `a'
                local fpr_t = (`a' / `n_t') * 100
                if (`a' + `b' == 0) | (`c' + `d' == 0) {
                    local pf = 1.0
                    local orv = .
                    local lov = .
                    local hiv = .
                    local ha = 0
                }
                else {
                    tabi `a' `b' \ `c' `d', exact
                    local pf = r(p_exact)
                    local aa = `a'
                    local bb = `b'
                    local cc = `c'
                    local dd = `d'
                    local ha = 0
                    if min(`aa', `bb', `cc', `dd') == 0 {
                        local aa = `aa' + 0.5
                        local bb = `bb' + 0.5
                        local cc = `cc' + 0.5
                        local dd = `dd' + 0.5
                        local ha = 1
                    }
                    local orv = (`aa' * `dd') / (`bb' * `cc')
                    local se  = sqrt(1/`aa' + 1/`bb' + 1/`cc' + 1/`dd')
                    local lov = exp(ln(`orv') - 1.96 * `se')
                    local hiv = exp(ln(`orv') + 1.96 * `se')
                }
                post pf_cgf ("`coh'") ("`tl'") ("`lv'") ("`cut'") ("`tgt'") ///
                    (`n_t') (`a') (`n_r') (`b') ///
                    (`fpr_t') (`fpr_r') (`fpr_t' - `fpr_r') (`orv') (`lov') (`hiv') (`pf') (`ha')
            }
        }
    }
    postclose pf_cgm
    postclose pf_cgf

    use `res_cgm', clear
    format AFR AMR EAS EUR SAS %6.3f
    format Red_Pct %6.2f
    export excel using "${OUT_DIR}\Stata_KQ3_FPR_ClinGen_SVI_80Tests.xlsx", ///
        sheet("Table2B_ClinGen_FPR") firstrow(variables) replace

    noisily display _newline as result "BANG 2B. FPR (%) & % CAT GIAM TRUNG BINH THEO NGUONG CLINGEN SVI PP3 (BA1_CC)"
    noisily list Tool Level Cutoff AFR AMR EAS EUR SAS Red_Pct, noobs sepby(Tool) abbreviate(16)

    use `res_cgf', clear
    gen long _ord = _n
    sort P_Fish _ord
    local m = _N
    gen double FDR_BH = min(1, P_Fish * `m' / _n)
    forvalues i = `=`m'-1'(-1)1 {
        replace FDR_BH = min(FDR_BH[`i'], FDR_BH[`i'+1]) in `i'
    }
    gen str3 Sig = cond(FDR_BH < 0.05, "YES", "NO")
    sort _ord
    drop _ord
    format FPR_Pop FPR_EUR Diff %7.3f
    format OR CI_Lo CI_Hi P_Fish FDR_BH %8.4f
    count if Sig == "YES"
    local n_cg_sig = r(N)
    sum P_Fish, meanonly
    local min_cg_p = string(r(min), "%6.4f")
    export excel using "${OUT_DIR}\Stata_KQ3_FPR_ClinGen_SVI_80Tests.xlsx", ///
        sheet("Fisher_80Tests_ClinGen") firstrow(variables) sheetreplace
    noisily display as text "  -> Tong hop 80 phep Fisher ClinGen SVI (Ref = EUR): `n_cg_sig'/80 dat FDR<0.05 | p nho nhat = `min_cg_p' (chi tiet trong Excel KQ3)."

    *===========================================================================
    * PHẦN 4: MỤC TIÊU 2 - FLEISS' κ, SPEARMAN ρ, COHEN'S κ & 6 MẪU XUNG ĐỘT
    *===========================================================================
    noisily display _newline as text "[4/4] Dang nap Complete-Case & tinh Fleiss' k, Spearman rho, Cohen's k, 6 mau xung dot..."

    tempfile master_cc
    local first_cc = 1
    foreach s in CC_Part1 CC_Part2 {
        import excel using "Step4_Data_CompleteCase_5Superpop.xlsx", sheet("`s'") firstrow clear
        keep AlphaMissense_Score ESM1b_Score REVEL_Score AF_ALL AF_AFR AF_AMR AF_EAS AF_EUR AF_SAS AF_MAX_5SUPER
        capture destring AlphaMissense_Score ESM1b_Score REVEL_Score AF_ALL AF_AFR AF_AMR AF_EAS AF_EUR AF_SAS AF_MAX_5SUPER, replace force
        if `first_cc' == 1 {
            save `master_cc', replace
            local first_cc = 0
        }
        else {
            append using `master_cc'
            save `master_cc', replace
        }
    }
    use `master_cc', clear
    count
    local n_cc_tot = r(N)

    gen double am_al    = AlphaMissense_Score
    gen double esm_al   = -ESM1b_Score
    gen double rev_al   = REVEL_Score
    gen byte pred_am    = (AlphaMissense_Score >= 0.564 - 1e-9)
    gen byte pred_esm1b = (ESM1b_Score <= -7.5 + 1e-9)
    gen byte pred_revel = (REVEL_Score >= 0.50 - 1e-9)
    gen byte n_patho    = pred_am + pred_esm1b + pred_revel
    gen byte n_benign   = 3 - n_patho
    gen byte is_ba1_any = (AF_MAX_5SUPER > 0.05 + 1e-9 & !missing(AF_MAX_5SUPER))
    gen double _f_Pi    = (n_patho*(n_patho - 1) + n_benign*(n_benign - 1)) / 6

    tempfile res_fl res_pr res_cf
    postfile pf_fl str8 Scope str4 Pop long N double(Fleiss_K Agree_Pct Disc_Pct) ///
        long(All_Ben All_Pat Disc_N) using `res_fl', replace
    postfile pf_pr str8 Scope str4 Pop str16 Pair long N ///
        double(Rho P_Rho Cohen_K Agree_Pct Disc_Pct) ///
        long(Both_P Both_B M1_Only M2_Only) using `res_pr', replace

    foreach sc in poly ba1 {
        local sl = cond("`sc'" == "poly", "All_CC", "BA1_CC")
        foreach sp in ALL AFR AMR EAS EUR SAS {
            if "`sc'" == "poly" {
                local fc = cond("`sp'" == "ALL", "1 == 1", "(AF_`sp' > 0 & !missing(AF_`sp'))")
            }
            else {
                local fc "(AF_`sp' > 0.05 + 1e-9 & !missing(AF_`sp'))"
            }
            count if `fc'
            local N = r(N)

            sum _f_Pi if `fc', meanonly
            local P_bar = r(mean)
            sum n_patho if `fc', meanonly
            local p1 = r(sum) / (3 * `N')
            local Pe = (1 - `p1')^2 + `p1'^2
            local fk = cond(abs(1 - `Pe') < 1e-12, 1.0, (`P_bar' - `Pe') / (1 - `Pe'))

            count if `fc' & n_patho == 0
            local ub = r(N)
            count if `fc' & n_patho == 3
            local up = r(N)
            local nd = `N' - `ub' - `up'
            post pf_fl ("`sl'") ("`sp'") (`N') (`fk') (((`ub' + `up') / `N') * 100) ((`nd' / `N') * 100) (`ub') (`up') (`nd')

            forvalues p = 1/3 {
                if `p' == 1 {
                    local pl "AM vs ESM1b"
                    local s1 "am_al"
                    local s2 "esm_al"
                    local b1 "pred_am"
                    local b2 "pred_esm1b"
                }
                if `p' == 2 {
                    local pl "AM vs REVEL"
                    local s1 "am_al"
                    local s2 "rev_al"
                    local b1 "pred_am"
                    local b2 "pred_revel"
                }
                if `p' == 3 {
                    local pl "ESM1b vs REVEL"
                    local s1 "esm_al"
                    local s2 "rev_al"
                    local b1 "pred_esm1b"
                    local b2 "pred_revel"
                }
                spearman `s1' `s2' if `fc'
                local rv = r(rho)
                local rp = r(p)
                capture kap `b1' `b2' if `fc'
                local kv = cond(_rc == 0 & !missing(r(kappa)), r(kappa), 1.0)
                count if `fc' & `b1' == 1 & `b2' == 1
                local bp = r(N)
                count if `fc' & `b1' == 0 & `b2' == 0
                local bb = r(N)
                count if `fc' & `b1' == 1 & `b2' == 0
                local m1 = r(N)
                count if `fc' & `b1' == 0 & `b2' == 1
                local m2 = r(N)
                post pf_pr ("`sl'") ("`sp'") ("`pl'") (`N') ///
                    (`rv') (`rp') (`kv') (((`bp' + `bb') / `N') * 100) (((`m1' + `m2') / `N') * 100) ///
                    (`bp') (`bb') (`m1') (`m2')
            }
        }
    }
    postclose pf_fl
    postclose pf_pr

    * 6 mẫu xung đột
    count if n_patho > 0 & n_patho < 3
    local t_all_d = r(N)
    count if is_ba1_any == 1 & n_patho > 0 & n_patho < 3
    local t_ba1_d = r(N)
    count if is_ba1_any == 1 & n_patho == 3
    local n_all3_fp = r(N)

    postfile pf_cf str24 Pattern long All_N double All_Pct long BA1_N double BA1_Pct using `res_cf', replace
    forvalues j = 1/6 {
        if `j' == 1 {
            local cn "AM=B | ESM1b=P | REVEL=B"
            local cc "pred_am==0 & pred_esm1b==1 & pred_revel==0"
        }
        if `j' == 2 {
            local cn "AM=P | ESM1b=P | REVEL=B"
            local cc "pred_am==1 & pred_esm1b==1 & pred_revel==0"
        }
        if `j' == 3 {
            local cn "AM=B | ESM1b=P | REVEL=P"
            local cc "pred_am==0 & pred_esm1b==1 & pred_revel==1"
        }
        if `j' == 4 {
            local cn "AM=P | ESM1b=B | REVEL=B"
            local cc "pred_am==1 & pred_esm1b==0 & pred_revel==0"
        }
        if `j' == 5 {
            local cn "AM=B | ESM1b=B | REVEL=P"
            local cc "pred_am==0 & pred_esm1b==0 & pred_revel==1"
        }
        if `j' == 6 {
            local cn "AM=P | ESM1b=B | REVEL=P"
            local cc "pred_am==1 & pred_esm1b==0 & pred_revel==1"
        }
        count if `cc'
        local na = r(N)
        count if is_ba1_any == 1 & `cc'
        local nb = r(N)
        post pf_cf ("`cn'") (`na') ((`na' / `t_all_d') * 100) (`nb') ((`nb' / `t_ba1_d') * 100)
    }
    post pf_cf ("TOTAL_DISCORDANT") (`t_all_d') (100.00) (`t_ba1_d') (100.00)
    postclose pf_cf

    * Xuất & in gọn Bảng 3A, 3B, 3C
    use `res_fl', clear
    format Fleiss_K %7.4f
    format Agree_Pct Disc_Pct %7.3f
    export excel using "${OUT_DIR}\Stata_KQ4_Concordance_Conflicts.xlsx", ///
        sheet("Table3A_Fleiss_Kappa") firstrow(variables) replace
    noisily display _newline as result "BANG 3A. DONG THUAN DA MO HINH FLEISS' KAPPA (K = 3 AI, Complete-Case = `n_cc_tot')"
    noisily list Scope Pop N Fleiss_K Agree_Pct Disc_Pct All_Ben All_Pat Disc_N, noobs sepby(Scope) abbreviate(12)

    use `res_pr', clear
    format Rho Cohen_K %7.4f
    format P_Rho %10.3g
    format Agree_Pct Disc_Pct %7.3f
    export excel using "${OUT_DIR}\Stata_KQ4_Concordance_Conflicts.xlsx", ///
        sheet("Table3B_Spearman_CohensKappa") firstrow(variables) sheetreplace
    noisily display _newline as result "BANG 3B. SPEARMAN RHO & COHEN'S KAPPA TUNG CAP (NHOM ALL; DU 6 NHOM TRONG EXCEL KQ4)"
    noisily list Scope Pair Rho Cohen_K Agree_Pct Both_P M1_Only M2_Only if Pop == "ALL", ///
        noobs sepby(Scope) abbreviate(16)

    use `res_cf', clear
    format All_Pct BA1_Pct %6.2f
    export excel using "${OUT_DIR}\Stata_KQ4_Concordance_Conflicts.xlsx", ///
        sheet("Table3C_Conflict_Patterns") firstrow(variables) sheetreplace
    noisily display _newline as result "BANG 3C. PHAN BO 6 MAU XUNG DOT (NGOAI RA CO `n_all3_fp' BIEN THE BA1 BI CA 3 AI BAO SAI)"
    noisily list Pattern All_N All_Pct BA1_N BA1_Pct, noobs separator(6) abbreviate(24)

} // ket thuc quietly

display _newline as result _dup(118) "="
display as result "  HOAN TAT! 4 TEP EXCEL & 1 TEP LOG DA LUU TAI: ${OUT_DIR}"
display as result "    1. Stata_KQ1_Missingness_ChiSquare_Fisher.xlsx  (ChiSquare_Global_8Tests, Fisher_Pairwise_32Tests)"
display as result "    2. Stata_KQ2_FPR_Fisher_48Tests_Default.xlsx    (Table2A_FPR_Matrix, Table2C_Fisher_48Tests)"
display as result "    3. Stata_KQ3_FPR_ClinGen_SVI_80Tests.xlsx       (Table2B_ClinGen_FPR, Fisher_80Tests_ClinGen)"
display as result "    4. Stata_KQ4_Concordance_Conflicts.xlsx         (Table3A_Fleiss_Kappa, Table3B_Spearman_CohensKappa, Table3C_Conflict_Patterns)"
display as result "    5. Stata_All_Tests_Audit_Log.log"
display as result _dup(118) "="

qui log close
