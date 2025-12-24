#!/usr/bin/env Rscript
# derive_TCRen_from_contacts.R
# 从 residue-level contacts 表生成 TCRen potential（residue.aa.from,residue.aa.to,TCRen）

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
})


option_list <- list(
  make_option(c("--contacts"), type="character", help="contact maps CSV (must include pdb.id, residue.aa.from, residue.aa.to)"),
  make_option(c("--include_list"), type="character", default="",
              help="pdb id INCLUDE list (one per line). If empty, include all."),
  make_option(c("--exclude_list"), type="character", default="",
              help="pdb id EXCLUDE list (one per line)."),
  make_option(c("--pseudocount"), type="double", default=1,
              help="pseudocount added to all AA-pair counts"),
  make_option(c("--beta"), type="double", default=44,
              help="beta scaling factor"),
  make_option(c("--out"), type="character", default="TCRen_potential.csv",
              help="output CSV path"),
  make_option(c("--aa_levels"), type="character",
              default="A,I,L,V,R,H,K,C,M,S,T,D,E,N,Q,G,P,Y,F,W,-",
              help="comma-separated amino acid levels")
)

opt <- parse_args(OptionParser(option_list=option_list))


# -----------------------------
# 1. 读取 contacts 文件，并标准化 pdb.id（小写、无 .pdb 后缀）
# -----------------------------
contacts <- fread(opt$contacts)
required_cols <- c("pdb.id", "residue.aa.from", "residue.aa.to")
if (!all(required_cols %in% names(contacts))) {
  stop("contacts file must contain: pdb.id, residue.aa.from, residue.aa.to")
}

# normalize contacts$pdb.id to lowercase and strip optional ".pdb" suffix
contacts <- contacts %>%
  mutate(pdb.id = tolower(gsub("\\.pdb$", "", as.character(pdb.id))))


# -----------------------------
# 2. 处理 include / exclude 列表（自动去掉 .pdb 后缀）
# -----------------------------

normalize_ids <- function(v) {
  v <- tolower(v)
  v <- str_trim(v)
  v <- v[v != ""]
  v <- str_replace(v, "\\.pdb$", "")   # 去掉 .pdb 后缀
  v
}


if (opt$include_list != "" && file.exists(opt$include_list)) {
  include_ids <- normalize_ids(readLines(opt$include_list))
  contacts <- contacts %>% filter(pdb.id %in% include_ids)
}

if (opt$exclude_list != "" && file.exists(opt$exclude_list)) {
  exclude_ids <- normalize_ids(readLines(opt$exclude_list))
  contacts <- contacts %>% filter(!pdb.id %in% exclude_ids)
}


# -----------------------------
# 3. 去重：按 pdb / residue 对去重
# -----------------------------
contacts_unique = contacts ## 无需去重

# -----------------------------
# 4. 统计氨基酸对出现次数
# -----------------------------
aa_levels <- str_split(opt$aa_levels, ",")[[1]] %>% str_trim()

counts <- contacts_unique %>%
  group_by(residue.aa.from, residue.aa.to) %>%
  summarise(count = n(), .groups = "drop")

# 构建完整 21×21 AA 网格，补零并加 pseudocount
grid_full <- expand.grid(
  residue.aa.from = aa_levels,
  residue.aa.to = aa_levels,
  stringsAsFactors = FALSE
)

counts_full <- grid_full %>%
  left_join(counts, by = c("residue.aa.from", "residue.aa.to")) %>%
  mutate(count = ifelse(is.na(count), 0, count),
         count = count + opt$pseudocount)

# -----------------------------
# 5. 计算 TCRen potential
#    TCRen = -log2(obs/exp) / beta
#    obs/exp = count * total / (total.from * total.to)
# -----------------------------
counts_full <- counts_full %>%
  group_by(residue.aa.from) %>% mutate(total.from = sum(count)) %>%
  group_by(residue.aa.to) %>% mutate(total.to = sum(count)) %>%
  ungroup() %>%
  mutate(total = sum(count)) %>%
  mutate(TCRen = -log2(count * total / (total.from * total.to)) / opt$beta)

# -----------------------------
# 6. 输出结果
# -----------------------------
out_dt <- counts_full %>% select(residue.aa.from, residue.aa.to, TCRen)
fwrite(out_dt, opt$out, sep = ",")
cat("Wrote potential to:", opt$out, "\n")

