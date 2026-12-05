# Đánh giá tỷ lệ dương tính giả và độ đồng thuận của các mô hình học sâu AlphaMissense, ESM1b và REVEL trên các biến thể sai nghĩa lành tính phổ biến

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24865175.svg)](https://doi.org/10.5281/zenodo.24865175)

## 1. Tổng quan nghiên cứu

Kho lưu trữ này cung cấp trọn bộ quy trình phân tích tin sinh học 6 bước (thực hiện trên Google Colab Pro / Python), các tệp mã kiểm chứng thống kê độc lập (Stata), dữ liệu nguồn xuất bản, hình ảnh và bảng kiểm kê mã băm toàn vẹn (`SHA-256`) phục vụ nghiên cứu đánh giá ba mô hình dự đoán tác động biến thể sai nghĩa: **`AlphaMissense`** (học sâu tích hợp cấu trúc protein), **`ESM1b`** (mô hình ngôn ngữ protein không giám sát) và **`REVEL`** (mô hình tổng hợp rừng ngẫu nhiên có giám sát).

### Phạm vi dữ liệu và thiết kế quần thể

* **Quần thể tham chiếu:** `2.504` cá thể không cùng huyết thống (sau khi loại bỏ `698` mẫu có quan hệ huyết thống từ bộ `3.202` mẫu giải trình tự toàn hệ gen độ phủ sâu 30x `GRCh38` của Dự án 1000 Hệ gen Người), phân tầng thành **5 quần thể độc lập**:
  * `AFR` ($N = 661$) | `AMR` ($N = 347$) | `EAS` ($N = 504$) | `EUR` ($N = 503$) | `SAS` ($N = 489$).
* **Danh mục biến thể sai nghĩa (`MANE Select`):** `630.351` biến thể sai nghĩa đa hình duy nhất (`AC > 0`; tương ứng `879.611` lượt biến thể–quần thể), trong đó `594.437` biến thể (`94,30%`) thuộc tập **`Complete-Case`** có đầy đủ điểm số của cả ba mô hình (`91,93%–92,63%` ở từng quần thể).
* **Tập chuẩn âm tính sinh học (`BA1`, `AF > 5%`):** `33.363` biến thể sai nghĩa lành tính phổ biến duy nhất nằm trên `10.674` gen mã hóa protein (`102.812` lượt biến thể–quần thể; `65,24%` [`21.765` biến thể] chưa từng xuất hiện trên ClinVar), được đánh giá song song trên ba lát cắt bổ trợ:
  1. **`BA1 Full-Set`** (`102.812` lượt): Toàn bộ biến thể có tần suất alen quần thể `AF > 5%`.
  2. **`BA1 Complete-Case`** (`93.757` lượt; `91,01%–91,53%`): Tập lõi so sánh đối đầu công bằng có đủ điểm số của cả ba mô hình.
  3. **`BA1 ClinVar-Unseen`** (`69.956` lượt; `65,76%–68,87%`): Tập phân tích độ nhạy chống vòng lặp dữ liệu (*anti-circularity*), loại bỏ toàn bộ biến thể đã có mặt trên ClinVar.

## 2. Tóm tắt kết quả chính

1. **Không có thiên lệch khuyết dữ liệu trên tập `BA1` (Kiểm soát chất lượng Bước 4):** Kiểm định Pearson Chi-square toàn cục ($5 \times 2$, $df = 4$, hiệu chỉnh `BH-FDR` cho $m = 8$ phép kiểm định) xác nhận độ phủ điểm số đồng đều giữa cả 5 quần thể trên tập `BA1` (`CompleteCase_3Tools`: $\chi^2 = 5{,}0593$, $p = 0{,}2813$, $\text{FDR}_{\text{BH}} = 0{,}5583$; `ESM1b`: $\chi^2 = 4{,}4467$, $p = 0{,}3489$; `REVEL`: $\chi^2 = 2{,}8191$, $p = 0{,}5885$; `AlphaMissense`: đạt độ phủ `100%`). Trên toàn bộ biến thể đa hình ($N = 879.611$), nhóm `EUR` có tỷ lệ khuyết cao nhất (`8,073%`, đóng góp `65,41%` vào tổng $\chi^2 = 78{,}1129$), loại trừ giả thuyết bất lợi độ phủ đối với các quần thể ngoài châu Âu.
2. **Không có sự gia tăng tỷ lệ dương tính giả (`FPR`) theo quần thể so với `EUR` (Mục tiêu 1):** Trên toàn bộ `48` phép kiểm định Fisher chính xác hai phía ở ngưỡng mặc định (`AFR`, `AMR`, `EAS`, `SAS` so với `EUR` qua 3 lát cắt `BA1`, kèm `Crude OR`, KTC 95% Woolf và cơ chế dự phòng Haldane–Anscombe $+0{,}5$ khi có ô bằng `0`), **không có quần thể ngoài châu Âu nào ghi nhận sự gia tăng `FPR` có ý nghĩa thống kê** (toàn bộ $\text{FDR}_{\text{BH}} = 1{,}0$; giá trị $p$ danh nghĩa nhỏ nhất là $p = 0{,}0675$ ở cặp `AlphaMissense` `AFR` vs. `EUR`, $\text{OR} = 0{,}8830$, KTC 95%: `0,7739–1,0075`).
3. **Chênh lệch lớn về `FPR` mặc định giữa ba mô hình và hiệu quả hiệu chuẩn `ClinGen SVI PP3`:**
   * Tỷ lệ `FPR` ở ngưỡng mặc định trên `BA1 Complete-Case`: **`ESM1b` ($\le -7{,}5$)**: `11,16%–11,63%` (`EUR`: `11,379%`) $\gg$ **`AlphaMissense` ($\ge 0{,}564$)**: `2,106%–2,466%` (`EUR`: `2,379%`) $>$ **`REVEL` ($\ge 0{,}50$)**: `1,472%–1,554%` (`EUR`: `1,486%`) $>$ **`REVEL` ($\ge 0{,}75$)**: `0,211%–0,272%` (`EUR`: `0,220%`).
   * Áp dụng hệ ngưỡng hiệu chuẩn lâm sàng **ClinGen SVI `PP3`** cắt giảm mạnh `FPR` đồng đều trên cả 5 quần thể: `AlphaMissense` giảm từ `62,77%` (`PP3_Sup+` $\ge 0{,}792$, đưa `FPR` xuống `< 1%` ở mọi nhóm) đến `98,07%` (`PP3_VStr` $\ge 0{,}990$); `ESM1b` giảm xuống dưới `2%` (`1,84%–1,99%` tại `PP3_Sup+`); `REVEL` giảm từ `60,86%` (`PP3_Sup+`) đến `98,87%` (`PP3_Strong`).
4. **Độ đồng thuận và các mẫu xung đột (Mục tiêu 2):** Đánh giá bằng hệ số tương quan hạng Spearman ($\rho$), Cohen's $\kappa$ theo cặp, Fleiss' $\kappa$ đa công cụ và phân rã 6 mẫu xung đột (`UpSet`). Tỷ lệ bất đồng thuận giữa ba mô hình trên toàn hệ gen đạt `28,47%` (`169.261` biến thể), và trên tập `BA1` ghi nhận `4.325` biến thể bất đồng thuận (trong đó có `176` biến thể lành tính phổ biến bị cả ba mô hình đồng loạt dự đoán nhầm là gây bệnh).

## 3. Cấu trúc kho lưu trữ

```text
ai-missense-5superpop-benchmark/
├── README.md                                                        # Tài liệu mô tả dự án & hướng dẫn tái lập
├── LICENSE                                                          # Giấy phép MIT License
├── .gitignore                                                       # Loại trừ tệp VCF/Parquet
├── notebooks/
│   └── AI_Missense_5Superpop_Pipeline_Cells1_42.ipynb               # Quy trình Python đầy đủ 6 bước trên Colab Pro (Cells 1–42)
├── stata/
│   └── Run_All_Statistical_Tests.do                                 # Mã Stata kiểm chứng toàn bộ Chi-square, Fisher, ClinGen SVI, Spearman & Kappa
├── results/
│   ├── Master_Final_Report_Alt1_5Superpop.xlsx                      # Báo cáo Excel tổng hợp
│   └── Step4_Data_CompleteCase_5Superpop.xlsx                       # Dữ liệu chi tiết tập Complete-Case 3 AI (594.437 biến thể, 5 quần thể)
├── figures/
│   ├── Figure1_Workflow_BA1_5Superpop_600dpi.tiff                   # Hình xuất bản 1 (TIFF 600 DPI, nén LZW)
│   └── Figure2_Concordance_UpSet_5Superpop_600dpi.tiff              # Hình xuất bản 2 (TIFF 600 DPI, nén LZW)
└── reproducibility/
    └── artifact_checksums_sha256.tsv                                # Mã băm toàn vẹn SHA-256 của toàn bộ tệp đầu ra
```

> **Lưu ý về dữ liệu thô dung lượng lớn:** Các tệp VCF thô của 1000 Genomes, bảng điểm toàn hệ gen và các tệp trung gian `.parquet` / Excel vượt giới hạn `100 MB` của GitHub không được tải trực tiếp lên kho này. Toàn bộ nguồn dữ liệu gốc công khai và phiên bản sử dụng được liệt kê ở Mục 4 để đảm bảo khả năng tái lập trọn vẹn từ đầu.

## 4. Nguồn dữ liệu công khai

| Cơ sở dữ liệu | Phiên bản / Bản phát hành | Vai trò trong quy trình | Nguồn chính thức |
| :--- | :--- | :--- | :--- |
| **1000 Genomes Project (30x WGS)** | NYGC High-Coverage `GRCh38` (`20201028`, `3.202` $\to$ `2.504` mẫu độc lập) | Dữ liệu kiểu gen và tần suất alen 5 quần thể | [IGSR / EBI FTP](https://www.internationalgenome.org/) |
| **NCBI / Ensembl MANE Select** | Bản phiên mã lâm sàng chuẩn `GRCh38` | Chuẩn hóa vùng mã hóa CDS và chú giải biến thể sai nghĩa | [NCBI MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) |
| **AlphaMissense** | `v1.0` (bảng điểm tính sẵn `hg38`) | Tích hợp điểm dự đoán và đánh giá ngưỡng mặc định/ClinGen | [Google DeepMind / Zenodo](https://zenodo.org/records/8208688) |
| **ESM1b** | `v1.0` (điểm LLR biến thể sai nghĩa) | Tích hợp điểm mô hình ngôn ngữ protein không giám sát | [ESM1b Portal](https://huggingface.co/spaces/ntranoslab/esm_variants) |
| **REVEL** | `v1.3` (bảng điểm tính sẵn `GRCh38`) | Tích hợp điểm mô hình tổng hợp (`0,50`, `0,75`, ClinGen) | [REVEL Official](https://sites.google.com/site/revelgenomics/) |
| **ClinVar** | Bảng tổng hợp biến thể / VCF `GRCh38` | Phân tầng `BA1 ClinVar-Unseen` và kiểm kê nhãn B/LB vs. P/LP | [NCBI ClinVar](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/) |
| **Hiệu chuẩn ClinGen SVI PP3** | Pejaver et al. (2022) & cập nhật ClinGen SVI | Các ngưỡng hiệu chuẩn `PP3_Supporting`, `Moderate`, `Strong`, `VeryStrong` | [ClinGen SVI](https://clinicalgenome.org/) |

## 5. Hướng dẫn tái lập quy trình

### A. Quy trình Python

1. **Sao chép (clone) kho lưu trữ về máy:**
   ```bash
   git clone https://github.com/trongnhan2002/ai-missense-5superpop-benchmark.git
   cd ai-missense-5superpop-benchmark
   ```
2. **Môi trường chạy & thư viện Python:**
   * Mở tệp `notebooks/AI_Missense_5Superpop_Pipeline_Cells1_42.ipynb` trên Google Colab Pro (CPU + High-RAM); các cell khởi tạo ở đầu từng bước tự động cài đặt các công cụ tin sinh học (`bcftools`, `htslib`, `bedtools`, `aria2`) và thư viện Python (`duckdb`, `polars`, `pandas`, `scipy`, `statsmodels`, `scikit-learn`, `matplotlib`, `openpyxl`, `XlsxWriter`).
3. **Cấu hình đường dẫn dữ liệu và chạy tuần tự notebook (`notebooks/AI_Missense_5Superpop_Pipeline_Cells1_42.ipynb`):**
   * Cập nhật biến `DRIVE_BASE` ở đầu notebook trỏ về thư mục làm việc của bạn.
   * Chạy lần lượt từ **Bước 1** (Kiểm soát chất lượng mẫu & trích xuất vùng mã hóa CDS), **Bước 2** (Chuẩn hóa `MANE Select`), **Bước 3** (Tích hợp điểm 3 mô hình AI), **Bước 4** (Xây dựng tập `BA1` & kiểm định thiên lệch khuyết dữ liệu), **Bước 5** (Tính `FPR`, kiểm định Fisher + `BH-FDR`, Spearman $\rho$, Cohen's/Fleiss' $\kappa$, 6 mẫu xung đột), đến **Bước 6** (Xuất hình 600 DPI và tạo bảng kiểm kê mã băm `SHA-256`).

### B. Kiểm chứng thống kê độc lập trên Stata

Tệp mã độc lập `stata/Run_All_Statistical_Tests.do` kiểm chứng chéo toàn bộ kết quả thống kê từ Python:

* Cập nhật biến `global DATA_DIR` ở đầu tệp trỏ tới thư mục chứa các tệp Excel dữ liệu Bước 3–4 (`Step3_Data_Missense_Scored_Master.xlsx`, `Step4_Data_Common_Benign_BA1_5Superpop.xlsx`, `Step4_Data_CompleteCase_5Superpop.xlsx`) rồi chạy trong Stata Do-file Editor (`Ctrl + D`).
* Tệp tự động thực hiện trọn bộ 4 phần kiểm định: **Chi-square toàn cục ($5 \times 2$) & Fisher khuyết điểm** (`BH-FDR`), **48 phép Fisher ngưỡng mặc định** (`Crude OR`, KTC 95% Woolf, Haldane–Anscombe $+0{,}5$, `BH-FDR`), **10 ngưỡng ClinGen SVI PP3 & 80 phép Fisher**, và **Fleiss' $\kappa$, Spearman $\rho$, Cohen's $\kappa$, phân bố 6 mẫu xung đột**, xuất 4 tệp Excel và nhật ký `.log` khớp trực tiếp với `results/Master_Final_Report_Alt1_5Superpop.xlsx`.

## 6. Xác thực mã băm toàn vẹn (`SHA-256`)

Toàn bộ tệp sản phẩm đầu ra đều được ghi nhận dấu vân tay mật mã tại `reproducibility/artifact_checksums_sha256.tsv`.

| Tệp sản phẩm cốt lõi | Dung lượng (Bytes) | Mã băm `SHA-256` chuẩn |
| :--- | :---: | :--- |
| `results/Master_Final_Report_Alt1_5Superpop.xlsx` | `483.752` | `38d52adeeab0967bee2128706ea36e15b997031beec736af606c031860bd6909` |

**Kiểm tra trên Linux / macOS / WSL2:**
```bash
sha256sum results/Master_Final_Report_Alt1_5Superpop.xlsx
```

**Kiểm tra trên Windows (PowerShell):**
```powershell
Get-FileHash -Path ".\results\Master_Final_Report_Alt1_5Superpop.xlsx" -Algorithm SHA256
```

## 7. Trích dẫn và Giấy phép

### Trích dẫn (Citation)

Nếu bạn sử dụng quy trình, dữ liệu nguồn hoặc mã kiểm chứng từ kho lưu trữ này, vui lòng trích dẫn:

```bibtex
@software{le_2026_ai_missense_5superpop,
  author       = {Le, Tran Trong Nhan},
  title        = {Cross-Ancestry Evaluation of False-Positive Rates and Concordance of AlphaMissense, ESM1b, and REVEL on Common Benign (BA1) Missense Variants},
  year         = {2026},
  version      = {v1.0.0},
  publisher    = {Zenodo},
  url          = {https://github.com/trongnhan2002/ai-missense-5superpop-benchmark},
  doi          = {10.5281/zenodo.24865175}
}
```

* **DOI phiên bản `v1.0.0`:** [10.5281/zenodo.24865175](https://doi.org/10.5281/zenodo.24865175)
* **DOI khái niệm (Concept DOI — luôn trỏ về phiên bản mới nhất):** [10.5281/zenodo.24865174](https://doi.org/10.5281/zenodo.24865174)

### Giấy phép sử dụng

* **Mã nguồn (`notebooks/`, `stata/`):** Phát hành theo giấy phép [MIT License](LICENSE).
* **Bảng số liệu tổng hợp và Hình ảnh (`results/`, `figures/`):** Phát hành theo giấy phép [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

### Liên hệ

* **Tác giả:** Lê Trần Trọng Nhân
* **Đơn vị:** Đại học Y Dược TP. Hồ Chí Minh
* **Hỗ trợ kỹ thuật:** Vui lòng mở mục *Issues* trực tiếp trên kho lưu trữ GitHub này nếu có câu hỏi về mã nguồn hoặc quy trình tái lập.
