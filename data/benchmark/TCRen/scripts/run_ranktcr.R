# 0. 加载包与解析命令行参数
library.path <- .libPaths()
library("data.table", lib.loc = library.path)
suppressPackageStartupMessages(library("tidyverse", lib.loc = library.path)) ## 高阶数据变换函数
library("magrittr", lib.loc = library.path, warn.conflicts = FALSE)
library("optparse", lib.loc = library.path)
library("stringr", lib.loc = library.path)
 
# 1. 定义并解析命令行选项 *把用户输入读进opt 后续用opt$out等
option_list = list(
  make_option(c("-s", "--structures"), type="character", default="input_structures", 
              help="name of directory with input structures [default= %default]",
              metavar="character"),
  make_option(c("--imgt_map"), type="character", default="IMGT_map.csv",
            help="IMGT mapping file [default= %default]", metavar="character"),
  make_option(c("--pdb2tcr"), type="character", default="pdb_to_TCRtype.csv",
            help="PDB to TCR type mapping file [default= %default]", metavar="character"),
  make_option(c("-p", "--potential"), type="character", default="TCRen_potential.csv", 
              help="name of file with energy potential [default= %default]", 
              metavar="character"),
  make_option(c("-o", "--out"), type="character", default="output_TCRen", 
              help="name of directory with TCRen output [default= %default]",
              metavar="character"),
  make_option(c("-m", "--memory"), type="character", default="1G", 
              help="memory allocation [default= %default]",
              metavar="character")
); 
 
opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

MEMORY <- opt$memory

# -------------------------
# run_mir: 调用 MIR Java 工具的可靠封装
# - 支持传入单个 pdb 文件或目录（opt$structures）
# - 为每个输入 pdb 添加 "-I=<path>" 参数，使用 "-O=<out_prefix>"
# - 在找不到输入时会报错（避免出现 -I 后无参数的情况）
# -------------------------
run_mir <- function(input_str = NULL,
                    mir_path = file.path("mir-1.0-SNAPSHOT.jar"),
                    output_dir = file.path(opt$out, "structures_annotation"),
                    arg, # "annotate-structures", "compute-pdb-contacts"
                    print_log = FALSE) {

  # 1) 决定 input_files 列表
  if (is.null(input_str) || length(input_str) == 0) {
    # 根据 opt$structures 决定：如果是文件 -> 使用该文件；如果是目录 -> 列出目录下的 pdb
    if (file.exists(opt$structures) && !dir.exists(opt$structures)) {
      # opt$structures 是单个文件（可能带路径）
      input_files <- normalizePath(opt$structures, mustWork = TRUE)
    } else if (dir.exists(opt$structures)) {
      input_files <- list.files(opt$structures, pattern = "\\.pdb$", full.names = TRUE)
      if (length(input_files) == 0) {
        stop("No .pdb files found in structures directory: ", opt$structures)
      }
    } else {
      stop("opt$structures does not point to an existing file or directory: ", opt$structures)
    }
  } else {
    # input_str 显式提供；允许传入单个字符串（含空格分隔）或字符向量
    if (length(input_str) == 1 && grepl("\\s+", input_str)) {
      input_files <- strsplit(input_str, "\\s+")[[1]]
    } else {
      input_files <- input_str
    }
    # expand relative paths
    input_files <- sapply(input_files, function(x) x, USE.NAMES = FALSE)
  }

  # 2) 确保输出目录存在（output_dir 为 prefix 目录）
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 3) 构建 Java 参数：每个 input 文件使用 -I=<file>，输出使用 -O=<prefix>
  args <- c(paste0("-Xmx", MEMORY),
            "-cp", mir_path,
            "com.milaboratory.mir.scripts.Examples",
            arg)

  # add -I=... for each pdb
  i_args <- vapply(input_files, function(f) paste0("-I=", f), FUN.VALUE = "")
  args <- c(args, i_args)

  # add output prefix param (-O expects a prefix)
  # ensure output_dir ends without extra spaces
  out_prefix <- paste0(output_dir, "/")
  args <- c(args, paste0("-O=", out_prefix))

  if (print_log) {
    cat("Running java with args:\n", paste(shQuote(args), collapse = " "), "\n")
  }

  # 4) call Java
  res <- system2("java", args = args, stdout = TRUE, stderr = TRUE)
  res_txt <- paste(res, collapse = "\n")
  if (print_log) cat(res_txt, "\n")

  # 5) basic failure detection: Java prints usage or "Expected parameter" on stderr/stdout
  if (grepl("Expected parameter|Usage:|Exception|ClassNotFoundException", res_txt, ignore.case = TRUE)) {
    stop(sprintf("Java MIR call failed. Output:\n%s", res_txt))
  }

  invisible(TRUE)
}


system("java -version")

run_mir(arg = "annotate-structures")
run_mir(arg = "compute-pdb-contacts")

# 3. 读取并筛选 contacts（保留 residue-level 信息）
contacts <- fread(file.path(opt$out, "structures_annotation", "atomdist.txt")) %>%
  filter(dist <= 5, chain.id.from != chain.id.to) %>%
  select(-atom.from, -atom.to, -dist) %>%
  unique

# 输出 diagnostic 文件
contacts_filtered_path <- file.path(opt$out, "contacts_filtered.csv")
fwrite(contacts, contacts_filtered_path)
cat(paste0("Filtered contacts (dist <= 5) written to: ", contacts_filtered_path, "\n"))

# 4. 构造双向 contacts
contacts.full <- rbind(
  contacts,
  contacts %>% 
    rename(chain.id.from = chain.id.to,
           chain.id.to = chain.id.from,
           residue.index.from = residue.index.to,
           residue.index.to = residue.index.from)
)

# 5. 构建 general_resmarkup（链与残基注释）
general_resmarkup <- fread(file.path(opt$out, "structures_annotation", "general.txt")) %>% 
  merge(fread(file.path(opt$out, "structures_annotation", "resmarkup.txt"), blank.lines.skip = T)) %>%
  group_by(pdb.id, chain.id, region.type) %>% 
  mutate(region.start = min(residue.index)) %>% 
  ungroup 
  

## chain.type: TRA/TRB/PEPTIDE; region.type: CDR1/CDR2/CDR3/PEPTIDE

# --------------------------------------------
# 6. 生成 contact.map（PEPTIDE -> TCR 接触；region-relative pos）
# --------------------------------------------
# contacts.full 和 general_resmarkup 来自脚本前面部分
  contact.map <- contacts.full %>% 
  merge.data.frame(general_resmarkup %>% 
          select(pdb.id, chain.type.from = chain.type, chain.id.from = chain.id,
                 residue.index.from = residue.index, residue.aa.from = residue.aa,
                 region.type.from = region.type, region.start.from = region.start)) %>% 
  merge.data.frame(general_resmarkup %>% 
          select(pdb.id, chain.type.to = chain.type, chain.id.to = chain.id, 
                 residue.index.to = residue.index, residue.aa.to = residue.aa,
                 region.type.to = region.type, region.start.to = region.start)) %>% 
  mutate(pos.from = residue.index.from - region.start.from,
         pos.to = residue.index.to - region.start.to) %>% 
  # 这里我们保留 from = PEPTIDE, to = TCR alpha/beta
  filter(chain.type.from == "PEPTIDE",
         chain.type.to %in% c("TRA", "TRB")) %>% 
  select(pdb.id,
         chain.id.from, chain.type.from, region.type.from, pos.from, residue.aa.from,
         chain.id.to,   chain.type.to,   region.type.to, pos.to,   residue.aa.to)
  
    ## --- Add 6vm9, SC ---
  #select(pdb.id,
         #chain.id.from, residue.index.from, chain.id.to, residue.index.to, chain.type.to,
         #region.type.to, residue.aa.to, chain.type.from, residue.aa.from)

## --- 补充制作 6vm9.pdb 的 contact 信息并写入文件 ---
#cat("=== Contact map for 6vm9.pdb ===\n")

# 写入 6vm9.txt（制表符分隔，更整洁）
#write.table(contact.map,
#            file = "6vm9.txt",
#            sep = "\t",
#            quote = FALSE,
#            row.names = FALSE)
#cat("Contact map saved to 6vm9.txt\n")



# 记录一些 diagnostic 信息
cat("contact.map rows:", nrow(contact.map), "\n")
# --------------------------------------------
# 7-10: 读取 IMGT_map、映射 contact -> IMGT，并计算针对 7 个 candidate TCR 的 score
# 说明：
#  - IMGT_map: wide -> long，保留 tcr_pos_region (region-relative pos) 与 tcr_aa
#  - contact.map 已经包含 pos.to（region-relative），我们按 (chain, region, pos, real_TCR) 去匹配 imgt_long
#  - 对每个成功映射到 imgt_pos 的 contact，展开到 7 个 candidate TCR（TCR1..TCR7）
#  - 如果 candidate 在某个 imgt_pos 上缺失 AA (NA)，该位置贡献 0；否则取 potential 表中对应对的 value
# --------------------------------------------

# 读取两张表（让 fread 自动猜分隔，strip 白空）
pdb2tcr <- fread(file.path(opt$pdb2tcr), header = TRUE, strip.white = TRUE)
imgt_map <- fread(file.path(opt$imgt_map), header = TRUE, strip.white = TRUE)
print("IMGT_map columns:"); print(names(imgt_map))
print("pdb2tcr columns:"); print(names(pdb2tcr))

# sanity checks
if(!all(c("imgt_pos","region","chain") %in% names(imgt_map))){
  stop("IMGT_map.csv must contain columns: imgt_pos, region, chain")
}
if(!all(c("pdb.id","TCR_type") %in% names(pdb2tcr))){
  stop("pdb_to_TCRtype.csv must contain columns: pdb.id, TCR_type")
}

# ---------------------------
# wide -> long：pos 与 aa 合并
# ---------------------------
library(tidyr)
library(dplyr)

imgt_long_pos <- imgt_map %>%
  pivot_longer(cols = matches("\\.pos$"),
               names_to = "tcr_pos_col",
               values_to = "tcr_pos_region") %>%
  mutate(tcr_name = stringr::str_replace(tcr_pos_col, "\\.pos$", "")) %>%
  select(imgt_pos, region, chain, tcr_name, tcr_pos_region)

imgt_long_aa <- imgt_map %>%
  pivot_longer(cols = matches("\\.aa$"),
               names_to = "tcr_aa_col",
               values_to = "tcr_aa") %>%
  mutate(tcr_name = stringr::str_replace(tcr_aa_col, "\\.aa$", "")) %>%
  select(imgt_pos, region, chain, tcr_name, tcr_aa)

imgt_long <- imgt_long_pos %>%
  left_join(imgt_long_aa, by = c("imgt_pos","region","chain","tcr_name")) %>%
  mutate(tcr_pos_region = as.integer(tcr_pos_region))

# --- 强制保证 tcr_aa 列存在（若 pivot 过程中没有这一列，则创建全 NA 的字符列） ---
if(! "tcr_aa" %in% names(imgt_long)) {
  imgt_long <- imgt_long %>% mutate(tcr_aa = NA_character_)
}

# diagnostic: 看一下 imgt_long 的前几行，确认列存在
cat("imgt_long sample:\n"); print(head(imgt_long))
#imgt_pos region chain tcr_name tcr_pos_region tcr_aa
#105     CDR3   TRA    TCR1         1             A
#105     CDR3   TRA    TCR2         1             A
#...


# ---------------------------
# 把 contact.map 与 pdb2tcr 对齐得到 real_TCR（并丢弃没有映射的 pdb）
# ---------------------------
contact.map <- contact.map %>%
  left_join(pdb2tcr, by = "pdb.id") %>%
  rename(real_TCR = TCR_type)

if(any(is.na(contact.map$real_TCR))){
  warning("Some pdb.id have no mapping to TCR_type; these contacts will be dropped.")
  contact.map <- contact.map %>% filter(!is.na(real_TCR))
}

# 用 chain/region/pos/real_TCR 去匹配 imgt_long（得到 imgt_pos）
contact.map_imgt <- contact.map %>%
  left_join(imgt_long,
            by = c("chain.type.to" = "chain",
                   "region.type.to" = "region",
                   "pos.to" = "tcr_pos_region",
                   "real_TCR" = "tcr_name"))

# 报告并丢弃未匹配到 imgt_pos 的 contacts（按你要求直接丢弃）
n_unmatched <- contact.map_imgt %>% filter(is.na(imgt_pos)) %>% nrow()
cat("contact.map rows unmatched to IMGT_map (will be discarded):", n_unmatched, "\n")
if(n_unmatched > 0){
  print(head(contact.map_imgt %>% filter(is.na(imgt_pos)) %>%
               select(pdb.id, chain.id.to, chain.type.to, region.type.to, pos.to, residue.aa.to, real_TCR)))
}
contact.map_imgt <- contact.map_imgt %>% filter(!is.na(imgt_pos))

if(nrow(contact.map_imgt) == 0) stop("No contacts mapped to IMGT positions — nothing to score.")

cat("contact.map_imgt sample:\n"); print(head(contact.map_imgt))

# ---------------------------
# 为避免重复计分：对每个 (pdb.id, imgt_pos) 保留一条 contact（这里保留第一条；若你有 dist 列并要按最短距离选择可改成 slice_min）
# ---------------------------
## 无需unique, 统计所有的contact pairs, SC
#contacts_imgt_unique <- contact.map_imgt %>%
#  arrange(pdb.id, chain.id.to, region.type.to, pos.to) %>%   # 按你希望的优先级排序
#  distinct(pdb.id, imgt_pos, chain.type.to, .keep_all = TRUE) ## Add 'chain.type.to', SC
contacts_imgt_unique = contact.map_imgt


cat("contacts_imgt_unique rows (unique imgt_pos per pdb):", nrow(contacts_imgt_unique), "\n")

# ---------------------------
# 展开到 7 个 candidate TCR（Cartesian），并从 imgt_long 拿到 candidate 的 AA（可能为 NA）
# ---------------------------
candidate_names <- paste0("TCR", 1:7)

# 在 join 前再次确保 imgt_long 中有 tcr_name / tcr_aa
if(! all(c("tcr_name","tcr_aa","imgt_pos", "chain") %in% names(imgt_long))){
  stop("imgt_long missing required columns (tcr_name, tcr_aa, imgt_pos)")
}

  ## Add "chain", SC
contacts_expanded <- contacts_imgt_unique %>%
  select(pdb.id, chain.id.to, chain.type.to, region.type.to, pos.to, residue.aa.from, imgt_pos, real_TCR) %>%
  tidyr::crossing(candidate_TCR = candidate_names) %>%
  # 在 join 时同时包含 'chain'，这样 imgt_pos 对 TRA/TRB 不会互相混淆
  left_join(
    imgt_long %>% select(imgt_pos, chain, tcr_name, tcr_aa),
    by = c("imgt_pos",
           "candidate_TCR" = "tcr_name",
           "chain.type.to" = "chain")
  ) %>%
  rename(candidate_aa = tcr_aa)

cat("contacts_expanded rows (contacts x candidate_TCR):", nrow(contacts_expanded), "\n")
cat("contacts_expanded sample:\n"); print(head(contacts_expanded))

# ---------------------------
# 读取 potential 并转成长表（value）
# ---------------------------
potential_dt <- fread(opt$potential) %>%
  as.data.table() %>%
  rename(value = TCRen)


cat("Potential sample:\n"); print(head(potential_dt))


# ---------------------------
# 计算 score：candidate_aa NA -> value 0；其余按 potential 累加。每个 imgt_pos 只计一次（因为 contacts_imgt_unique 已 collapse）
# ---------------------------
contacts_expanded2 <- contacts_expanded %>%
  mutate(residue.aa.to = candidate_aa)

contacts_with_value <- contacts_expanded2 %>%
  left_join(potential_dt,
            by = c("residue.aa.from" = "residue.aa.from",
                   "residue.aa.to"   = "residue.aa.to"))

contacts_with_value <- contacts_with_value %>%
  mutate(value = ifelse(is.na(value), 0, value))

energy.tcr <- contacts_with_value %>%
  group_by(pdb.id, candidate_TCR) %>%
  summarise(score = sum(value, na.rm = TRUE), .groups = "keep") %>%
  rename(complex.id = pdb.id, TCR = candidate_TCR) %>%
  arrange(complex.id, score)

# diagnostic
cat("Scoring done. Distinct complexes:", length(unique(energy.tcr$complex.id)), "\n")
cat("Sample scores:\n"); print(head(energy.tcr))

# --------------------------------------------
# 结果写出
out_file <- file.path(opt$out, "candidate_TCRs_TCRen.csv")
fwrite(energy.tcr, out_file)
cat(paste0("The ranked list of candidate TCRs can be found in file ", out_file, "\n"))





