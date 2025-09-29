#!/usr/bin/env python3
"""
创伤弧菌药物开发分析 - 运行脚本
严谨的科研流程执行
"""

import sys
import os
from pathlib import Path
from vibrio_drug_discovery import VibrioDrugDiscovery

def main():
    """运行创伤弧菌药物开发分析"""
    
    print("=" * 80)
    print("创伤弧菌（Vibrio vulnificus）药物开发分析")
    print("=" * 80)
    
    # 获取用户邮箱
    email = input("请输入您的邮箱地址（用于NCBI API）: ").strip()
    if not email:
        print("错误：必须提供邮箱地址")
        sys.exit(1)
    
    # 创建分析实例
    print("\n正在初始化分析环境...")
    analyzer = VibrioDrugDiscovery(email)
    
    # 运行完整分析
    print("\n开始运行完整的药物开发分析流程...")
    print("这包括：")
    print("1. 基因组数据获取（NCBI）")
    print("2. 毒力因子分析（VFDB）")
    print("3. 耐药基因预测（CARD/ResFinder）")
    print("4. 必需基因鉴定（DEG）")
    print("5. 药物靶点筛选")
    print("6. 分子对接准备（ZINC/DrugBank）")
    print("7. 可视化结果生成")
    print("8. 分析报告生成")
    
    try:
        results = analyzer.run_complete_analysis()
        
        print("\n" + "=" * 80)
        print("分析完成！")
        print("=" * 80)
        print(f"结果保存在: {analyzer.output_dir}")
        print(f"分析耗时: {results['analysis_time']:.2f}秒")
        print("\n生成的文件：")
        print(f"- 基因组数据: {len(results['genome_files'])} 个文件")
        print(f"- 毒力因子: {len(results['virulence_df'])} 个")
        print(f"- 耐药基因: {len(results['resistance_df'])} 个")
        print(f"- 必需基因: {len(results['essential_df'])} 个")
        print(f"- 药物靶点: {len(results['targets_df'])} 个")
        print(f"- 化合物: {len(results['docking_config']['compounds'])} 个")
        print("\n可视化图表：")
        viz_files = list(analyzer.viz_dir.glob("*.png"))
        for viz_file in viz_files:
            print(f"- {viz_file.name}")
        print("=" * 80)
        
    except Exception as e:
        print(f"\n分析过程中出现错误: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()