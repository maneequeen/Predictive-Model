# 0.环境准备------
# 设置CRAN镜像源为清华镜像（提高国内下载速度）
options("repos"= c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
# 设置Bioconductor镜像源为清华镜像
options(BioC_mirror="http://mirrors.tuna.tsinghua.edu.cn/bioconductor/")
# 检查并安装BiocManager（用于管理生物信息学工具包）
if (!requireNamespace("BiocManager", quietly = TRUE)) 
  install.packages("BiocManager")

# 定义依赖包列表（包含Bioconductor和CRAN包）
depens <- c('GSEABase', 'GSVA', 'cancerclass', 'mixOmics', 'sparrow', 'sva', 'ComplexHeatmap')
# 循环检查安装所有依赖包
for(i in 1:length(depens)){
  depen <- depens[i]
  # 如果未安装则用BiocManager安装（不自动更新）
  if (!requireNamespace(depen, quietly = TRUE))  
    BiocManager::install(depen, update = FALSE)
}

# 安装GitHub上的非标准包（这些包不在CRAN/Bioconductor中）
# 安装CoxBoost（生存分析模型）
if (!requireNamespace("CoxBoost", quietly = TRUE))
  devtools::install_github("binderh/CoxBoost")

# 安装fastAdaboost（分类模型）
if (!requireNamespace("fastAdaboost", quietly = TRUE))
  devtools::install_github("souravc83/fastAdaboost")

# 安装自定义工具包Mime（核心分析工具）
if (!requireNamespace("Mime", quietly = TRUE))
  devtools::install_github("l-magnificence/Mime")

# 按照coxboost
#install.packages("remotes")
remotes::install_github("binderh/CoxBoost")

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

# 1.导入数据------
# 设置工作目录到本地路径（包含代码和数据）
setwd("C:/Users/cq/Desktop/research/mime_survival")
source("C:/Users/cq/Desktop/research/mime_survival/renv/activate.R")
renv::restore()

# 加载核心工具包
library(Mime1)
library(CoxBoost)
library(randomForestSRC)
# 加载外部数据（包含训练/验证数据集和基因列表）
# 示例队列数据（Dataset1作为训练集，其他为验证集）
temp_env <- new.env()
load("C:/Users/cq/Desktop/research/mime_survival/extra data/Example.cohort.Rdata", envir = temp_env)
cohort_data <- get(ls(temp_env)[1], envir = temp_env)
rm(temp_env)

load("C:/Users/cq/Desktop/research/mime_survival/extra data/genelist.Rdata")
# 检查数据结构（前5行）
#head(list_train_vali_Data$Dataset1[1:5, 1:5])
#head(list_train_vali_Data$Dataset2[1:5, 1:5])

cat("--- 队列数据的结构 ---\n")
str(cohort_data, max.level = 1) # max.level=1 可以让输出更简洁
head(cohort_data$Dataset1[1:5, 1:5])
head(cohort_data$Dataset2[1:5, 1:5])

cat("\n--- 基因列表 ---\n")
head(genelist)

# 记录起始时间
start_time <- Sys.time()
cat("Starting at:", format(start_time), "\n")
# 使用系统时间监控模型训练时长

time_taken <- system.time({
  # 调用核心建模函数 ML.Dev.Prog.Sig
  res <- ML.Dev.Prog.Sig(
    train_data = cohort_data$Dataset1,  # 主训练集
    list_train_vali_Data = cohort_data, # 全部数据集
    unicox.filter.for.candi = T,                # 先用单变量Cox筛选基因
    unicox_p_cutoff = 0.05,                     # 单变量筛选阈值
    candidate_genes = genelist,                 # 候选基因列表
    mode = 'all', # /'RSF 只运行这一种算法      # 使用全部10种算法及组合
    nodesize = 5,                               # 决策树节点大小参数
    seed = 5201314                             # 随机种子
  )
})
# 输出运行时间
end_time <- Sys.time()
cat("Ending at:", format(end_time), "\n")
cat("\nTime taken:\n")
print(time_taken)

# 2.绘图结果------
## 2.1 C-index---------
### 2.1.1 绘制所有模型的C-index热图---------
pdf('1_Heatmap_C_index.pdf', width = 6.3, height = 12)
cindex_dis_all(
  res,  # 模型结果对象
  validate_set = names(cohort_data)[-1],  # 验证集名称
  order = names(cohort_data),            # 排序顺序
  width = 0.35                                    # 热图单元格宽度
)
dev.off()


### 2.1.2 绘制最佳模型的C-index---------
pdf('2_Best_model_C_index.pdf', width = 8, height = 2.33)
cindex_dis_select(
  res,
  model = "StepCox[forward] + plsRcox",  # 选择的最佳模型
  order = names(cohort_data)    # 排序顺序
)
dev.off()


### 2.1.3 绘制生存曲线---------
survplot <- vector("list", 2) 
for (i in c(1:2)) {
  # 为每个数据集生成生存曲线
  print(survplot[[i]] <- rs_sur(
    res, 
    model_name = "StepCox[forward] + plsRcox",  # 使用的模型
    dataset = names(cohort_data)[i],   # 数据集名称
    median.line = "hv",    # 中位生存线类型
    cutoff = 0.5,          # 风险分组的截断值
    conf.int = T,          # 显示置信区间
    xlab = "Day",          # X轴标签
    pval.coord = c(1000,0.9)  # p值位置
  ))
}
# 合并生存曲线图
pdf('3_survival_curve(sur_km).pdf', width = 12.36, height = 5.77)
aplot::plot_list(gglist = survplot, ncol = 2)
dev.off()



## 2.2 计算各模型在不同时间点的AUC---------
### 2.2.1 1年AUC---------
all.auc.1y <- cal_AUC_ml_res(
  res.by.ML.Dev.Prog.Sig = res,  # 模型结果
  train_data = cohort_data[["Dataset1"]],  # 训练数据
  inputmatrix.list = cohort_data,          # 所有数据集
  mode = 'all',                  # 模式需与建模时一致
  AUC_time = 1,                  # 1年生存期
  auc_cal_method = "KM"           # 使用Kaplan-Meier方法
)
### 2.2.2 3年AUC---------
#（参数同上）
all.auc.3y <- cal_AUC_ml_res(
  res, 
  cohort_data[["Dataset1"]],
  cohort_data,
  mode = 'all',
  AUC_time = 3,
  auc_cal_method = "KM"
)
### 2.2.3 5年AUC---------
#（参数同上）
all.auc.5y <- cal_AUC_ml_res(
  res, 
  cohort_data[["Dataset1"]],
  cohort_data,
  mode = 'all',
  AUC_time = 5,
  auc_cal_method = "KM"
)
### 2.2.4 绘制1年、3年、5年AUC及ROC结果---------
# 绘制1年AUC结果
pdf('4a_1year_AUC.pdf', width = 7.2, height = 12)
auc_dis_all(
  all.auc.1y,
  dataset = names(cohort_data),       # 所有数据集名称
  validate_set = names(cohort_data)[-1],  # 验证集
  order = names(cohort_data),        # 排序
  width = 0.35,                              # 热图单元格宽度
  year = 1                                    # 时间点（1年）
)
dev.off()
# 绘制最佳模型的ROC曲线（1年）
pdf('4b_1year_AUC_by_best_model.pdf', width = 7.08, height = 6)
roc_vis(
  all.auc.1y,
  model_name = "StepCox[forward] + plsRcox",  # 选择的最佳模型
  dataset = names(cohort_data),      # 数据集列表
  order = names(cohort_data),        # 排序
  anno_position = c(0.65,0.55),               # AUC值标注位置
  year = 1                                    # 时间点
)
dev.off()
pdf('5a_3year_AUC.pdf',width = 7.2, height = 12)
auc_dis_all(all.auc.3y,
            dataset = names(cohort_data),
            validate_set=names(cohort_data)[-1],
            order= names(cohort_data),
            width = 0.35,
            year=1)
dev.off()
#Plot ROC of specific model among different datasets:
pdf('5b_3year_AUC_by_best_model.pdf',width = 7.08, height = 6)
roc_vis(all.auc.3y,
        model_name = "StepCox[forward] + plsRcox",
        dataset = names(cohort_data),
        order= names(cohort_data),
        anno_position=c(0.65,0.55),
        year=1)
dev.off()
pdf('6a_5year_AUC.pdf',width = 7.2, height = 12)
auc_dis_all(all.auc.5y,
            dataset = names(cohort_data),
            validate_set=names(cohort_data)[-1],
            order= names(cohort_data),
            width = 0.35,
            year=1)
dev.off()
#Plot ROC of specific model among different datasets:
pdf('6b_5year_AUC_by_best_model.pdf',width = 7.08, height = 6)
roc_vis(all.auc.5y,
        model_name = "StepCox[forward] + plsRcox",
        dataset = names(cohort_data),
        order= names(cohort_data),
        anno_position=c(0.65,0.55),
        year=1)
dev.off()



### 2.2.5 绘制最佳模型在不同时间点的AUC比较---------
pdf('7_135year_AUC_by_best_model.pdf', width = 12, height = 2)
auc_dis_select(
  list(all.auc.1y, all.auc.3y, all.auc.5y),  # 三个时间点的结果
  model_name = "StepCox[forward] + plsRcox", # 模型名称
  dataset = names(cohort_data),     # 数据集
  order = names(cohort_data),       # 排序
  year = c(1,3,5)                           # 三个时间点
)
dev.off()


## 2.3 最佳模型的单因素Cox回归meta分析---------
# 计算单因素Cox回归结果
unicox.rs.res <- cal_unicox_ml_res(
  res.by.ML.Dev.Prog.Sig = res,         # 模型结果
  optimal.model = "StepCox[forward] + plsRcox",  # 选择的最佳模型
  type = 'categorical'                   # 分类变量（高/低风险组）
)
# 进行meta分析
metamodel <- cal_unicox_meta_ml_res(input = unicox.rs.res)
# 调整数据框列顺序
metamodel$data <- metamodel$data[, c(1:6,8,9,7)]
# 可视化meta分析结果
pdf('8_Cox_regression_by_best_model.pdf', width = 11, height = 4.5)
meta_unicox_vis(
  metamodel,                          # meta分析结果
  dataset = names(cohort_data)  # 数据集名称
)
dev.off()



### 2.3.1 计算已发表模型的风险分数---------
rs.glioma.lgg.gbm <- cal_RS_pre.prog.sig(
  use_your_own_collected_sig = FALSE,  # 使用内置签名
  type.sig = c('LGG','GBM','Glioma'),  # 模型类型
  list_input_data = cohort_data  # 输入数据
)
### 2.3.2 比较HR值---------
pdf('9_HR_compare_with_other_models.pdf', width = 17, height = 4.5)
HR_com(
  rs.glioma.lgg.gbm,                  # 已发表模型的结果
  res,                                # 当前研究结果
  model_name = "StepCox[forward] + plsRcox",  # 当前研究的最佳模型
  dataset = names(cohort_data),      # 数据集
  type = "categorical"                # 变量类型
)
dev.off()


### 2.3.3 计算已发表模型的C-index---------
cc.glioma.lgg.gbm <- cal_cindex_pre.prog.sig(
  use_your_own_collected_sig = FALSE,  # 使用内置签名
  type.sig = c('Glioma','LGG','GBM'),  # 模型类型
  list_input_data = cohort_data  # 输入数据
)

### 2.3.4 比较C-index---------
pdf('10_C_index_compare_with_other_models.pdf', width = 7, height = 12)
cindex_comp(
  cc.glioma.lgg.gbm,                    # 已发表模型C-index
  res,                                  # 当前研究结果
  model_name = "StepCox[forward] + plsRcox",  # 当前研究的最佳模型
  dataset = names(cohort_data)       # 数据集
)
dev.off()


### 2.3.5 计算已发表模型的AUC（1年期）---------
auc.glioma.lgg.gbm.1 <- cal_auc_pre.prog.sig(
  use_your_own_collected_sig = FALSE,  # 使用内置签名
  type.sig = c('Glioma','LGG','GBM'),  # 模型类型
  list_input_data = cohort_data,  # 输入数据
  AUC_time = 1,                         # 1年生存期
  auc_cal_method = 'KM'                 # 计算方法
)

# 比较AUC
pdf('11_AUC_compare_with_other_models.pdf', width = 7, height = 12)
auc_comp(
  auc.glioma.lgg.gbm.1,                # 已发表模型AUC
  all.auc.1y,                          # 当前研究AUC结果
  model_name = "StepCox[forward] + plsRcox",  # 当前研究的最佳模型
  dataset = names(cohort_data)       # 数据集
)
dev.off()


# 3.补充------
## 3.1 基因相关性分析------------------
dataset_col<-c("#3182BDFF","#E6550DFF")
corplot <- list()
for (i in c(1:2)) 
  print(corplot[[i]]<-cor_plot(cohort_data[[i]],
                               dataset=names(cohort_data)[i],
                               color = dataset_col[i],
                               feature1="PSEN2",
                               feature2="WNT5B",
                               method="pearson"))
p1 <- aplot::plot_list(gglist=corplot,ncol=2)
ggsave(filename = "12_suppl_gene_cor.pdf", plot = p1, width = 12,height = 6)


## 3.2 基因KM分析------------------
survplot <- vector("list",2) 
for (i in c(1:2))
  print(survplot[[i]]<-core_feature_sur("PSEN2",
                                        InputMatrix=cohort_data[[i]],
                                        dataset = names(cohort_data)[i],
                                        #color=c("blue","green"),
                                        median.line = "hv",
                                        cutoff = 0.5,
                                        conf.int = T,
                                        xlab="Day",pval.coord=c(1000,0.9)))

p2 <- aplot::plot_list(gglist=survplot,ncol=2)
ggsave(filename = "12_suppl_gene_km.pdf", plot = p2, width = 12,height = 6)

## 3.3 immune heatmap------------------
#BiocManager::install("immunedeconv") 注意不要更新randomForestSRC
#remotes::install_github("omnideconv/immunedeconv")
test.devo <- TME_deconvolution_all(cohort_data)
p3 <- immuno_heatmap(res,
              test.devo,
              model_name="StepCox[backward] + plsRcox",
              dataset="Dataset1")
pdf(file = "12_suppl_immune_heatmap.pdf", width = 12, height = 6)
draw(p3)
dev.off()

## 3.4 核心特征选择------------------
Corefeature <- ML.Corefeature.Prog.Screen(cohort_data$Dataset1, genelist, mode = "all",
                                          seed = 5201314,
                                          nodesize = 5)
core_feature_select(Corefeature)

## 3.5 核心特征排序（top10）------------------
core_feature_rank(Corefeature, top=10)

#install.packages("renv")
renv::init()


