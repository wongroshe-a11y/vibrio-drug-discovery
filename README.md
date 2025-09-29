# 创伤弧菌（Vibrio vulnificus）药物开发分析

这是一个完整的创伤弧菌药物开发分析流程，包括基因组数据获取、毒力因子分析、耐药基因预测、必需基因鉴定和分子对接。

## 功能特性

- **基因组数据获取**: 从NCBI下载V. vulnificus完整基因组
- **毒力因子分析**: 从VFDB提取毒力因子数据
- **耐药基因预测**: 使用CARD/ResFinder分析耐药基因
- **必需基因鉴定**: 使用DEG比对寻找必需生存基因
- **药物靶点筛选**: 过滤与人类同源性高的蛋白，聚焦关键系统
- **分子对接准备**: 从ZINC、DrugBank选择化合物进行对接

## 安装依赖

```bash
pip install -r requirements.txt
```

## 使用方法

### 方法1：使用简化脚本（推荐）

```bash
python run_analysis.py
```

### 方法2：直接运行主程序

```bash
python vibrio_vulnificus_drug_discovery.py
```

## 输出文件结构

```
vibrio_analysis/
├── genome_data/              # 基因组数据
│   └── vibrio_vulnificus_*.gb
├── virulence_factors/        # 毒力因子数据
│   └── virulence_factors.csv
├── resistance_genes/         # 耐药基因数据
│   └── resistance_genes.csv
├── essential_genes/          # 必需基因数据
│   └── essential_genes.csv
├── molecular_docking/        # 分子对接数据
│   ├── compounds.csv
│   ├── docking_config.json
│   └── run_docking.sh
├── filtered_drug_targets.csv # 过滤后的药物靶点
└── analysis_report.md        # 分析报告
```

## 分析流程

1. **基因组数据获取**: 从NCBI下载V. vulnificus完整基因组数据
2. **毒力因子分析**: 提取和分析毒力因子，识别关键致病机制
3. **耐药基因预测**: 预测潜在的耐药基因，了解耐药机制
4. **必需基因鉴定**: 识别细菌生存必需的基因作为潜在药物靶点
5. **药物靶点筛选**: 
   - 过滤与人类同源性高的蛋白（避免副作用）
   - 聚焦细胞壁合成、脂多糖、铁摄取等关键系统
6. **分子对接准备**: 选择天然产物和小分子化合物进行对接分析

## 关键筛选标准

- **人类同源性 < 0.3**: 避免对宿主产生副作用
- **必需性 > 0.8**: 确保是细菌生存必需的基因
- **关键系统聚焦**: 细胞壁合成、外膜蛋白、DNA复制、转录翻译等

## 下一步建议

1. 执行分子对接脚本获取结合亲和力数据
2. 分析对接结果，筛选高亲和力化合物
3. 进行体外活性测试验证
4. 优化先导化合物结构
5. 进行药代动力学和毒性评估

## 注意事项

- 需要有效的邮箱地址用于NCBI API
- 确保网络连接正常以下载基因组数据
- 分子对接需要安装AutoDock Vina软件
- 建议在Linux/Unix环境下运行分子对接

## 联系信息

如有问题或建议，请联系开发团队。