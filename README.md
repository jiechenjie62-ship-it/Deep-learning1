#!/usr/bin/env python3
"""
遗传进化分析脚本 - 系统发育树构建
用于分析DNA/RNA序列的进化关系

依赖库:
- Biopython: 序列处理和系统发育分析
- matplotlib: 可视化
- scikit-bio: 可选，用于高级分析

安装命令:
pip install biopython matplotlib scikit-bio

如果使用conda:
conda install -c conda-forge biopython matplotlib scikit-bio
"""

import os
import sys
import argparse
from typing import List, Tuple, Dict
import logging

# 配置日志
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

def check_dependencies():
    """检查必要的依赖库是否已安装"""
    required_packages = ['Bio', 'matplotlib']
    missing_packages = []

    for package in required_packages:
        try:
            __import__(package.lower() if package == 'Bio' else package)
        except ImportError:
            missing_packages.append(package)

    if missing_packages:
        logger.error(f"缺少必要的依赖库: {', '.join(missing_packages)}")
        logger.info("请使用以下命令安装:")
        logger.info("pip install biopython matplotlib")
        sys.exit(1)

class SequenceData:
    """序列数据类，用于存储和处理DNA/RNA序列"""

    def __init__(self, seq_id: str, sequence: str, description: str = ""):
        self.id = seq_id
        self.sequence = sequence.upper()
        self.description = description
        self.length = len(sequence)

    def __repr__(self):
        return f"SequenceData(id={self.id}, length={self.length})"

    def gc_content(self) -> float:
        """计算GC含量"""
        g_count = self.sequence.count('G')
        c_count = self.sequence.count('C')
        return (g_count + c_count) / self.length * 100 if self.length > 0 else 0

    def is_dna(self) -> bool:
        """检查是否为DNA序列"""
        dna_bases = {'A', 'T', 'C', 'G', 'N'}
        seq_bases = set(self.sequence)
        return seq_bases.issubset(dna_bases)

    def is_rna(self) -> bool:
        """检查是否为RNA序列"""
        rna_bases = {'A', 'U', 'C', 'G', 'N'}
        seq_bases = set(self.sequence)
        return seq_bases.issubset(rna_bases)

class PhylogeneticAnalyzer:
    """系统发育分析器"""

    def __init__(self):
        self.sequences: List[SequenceData] = []
        self.distance_matrix = None

    def read_fasta(self, filepath: str) -> List[SequenceData]:
        """
        读取FASTA格式的序列文件

        参数:
            filepath: FASTA文件路径

        返回:
            序列数据列表
        """
        sequences = []

        try:
            # 简单的FASTA解析器
            with open(filepath, 'r') as f:
                current_id = None
                current_seq = []
                current_desc = ""

                for line in f:
                    line = line.strip()
                    if not line:
                        continue

                    if line.startswith('>'):
                        # 保存前一个序列
                        if current_id is not None:
                            sequences.append(
                                SequenceData(current_id, ''.join(current_seq), current_desc)
                            )

                        # 开始新序列
                        header = line[1:].strip()
                        if ' ' in header:
                            current_id = header.split()[0]
                            current_desc = ' '.join(header.split()[1:])
                        else:
                            current_id = header
                            current_desc = ""
                        current_seq = []
                    else:
                        current_seq.append(line)

                # 保存最后一个序列
                if current_id is not None:
                    sequences.append(
                        SequenceData(current_id, ''.join(current_seq), current_desc)
                    )

            logger.info(f"从 {filepath} 读取了 {len(sequences)} 条序列")
            self.sequences = sequences
            return sequences

        except FileNotFoundError:
            logger.error(f"文件未找到: {filepath}")
            raise
        except Exception as e:
            logger.error(f"读取FASTA文件时出错: {e}")
            raise

    def calculate_pairwise_distance(self, seq1: str, seq2: str) -> float:
        """
        计算两条序列之间的成对距离（简单p距离）

        参数:
            seq1: 第一条序列
            seq2: 第二条序列

        返回:
            序列间的距离（0-1之间）
        """
        if len(seq1) != len(seq2):
            logger.warning("序列长度不同，将进行修剪")
            min_len = min(len(seq1), len(seq2))
            seq1 = seq1[:min_len]
            seq2 = seq2[:min_len]

        if min_len == 0:
            return 1.0

        # 计算差异位点
        differences = sum(1 for a, b in zip(seq1, seq2) if a != b)
        return differences / min_len

    def align_sequences_pairwise(self, seq1: str, seq2: str,
                                match_score: int = 1, mismatch_penalty: int = -1,
                                gap_penalty: int = -1) -> Tuple[str, str, int]:
        """
        使用Needleman-Wunsch算法进行全局双序列比对

        参数:
            seq1: 第一条序列
            seq2: 第二条序列
            match_score: 匹配得分
            mismatch_penalty: 错配罚分
            gap_penalty: 空位罚分

        返回:
            (aligned_seq1, aligned_seq2, score) - 比对后的序列和得分
        """
        # 简化的Needleman-Wunsch算法实现
        n, m = len(seq1), len(seq2)

        # 初始化得分矩阵
        score_matrix = [[0] * (m + 1) for _ in range(n + 1)]

        # 初始化第一行和第一列
        for i in range(n + 1):
            score_matrix[i][0] = i * gap_penalty
        for j in range(m + 1):
            score_matrix[0][j] = j * gap_penalty

        # 填充得分矩阵
        for i in range(1, n + 1):
            for j in range(1, m + 1):
                match = score_matrix[i-1][j-1] + (match_score if seq1[i-1] == seq2[j-1] else mismatch_penalty)
                delete = score_matrix[i-1][j] + gap_penalty
                insert = score_matrix[i][j-1] + gap_penalty
                score_matrix[i][j] = max(match, delete, insert)

        # 回溯得到比对结果
        aligned1, aligned2 = [], []
        i, j = n, m

        while i > 0 or j > 0:
            if i > 0 and j > 0 and score_matrix[i][j] == score_matrix[i-1][j-1] + \
               (match_score if seq1[i-1] == seq2[j-1] else mismatch_penalty):
                aligned1.append(seq1[i-1])
                aligned2.append(seq2[j-1])
                i -= 1
                j -= 1
            elif i > 0 and score_matrix[i][j] == score_matrix[i-1][j] + gap_penalty:
                aligned1.append(seq1[i-1])
                aligned2.append('-')
                i -= 1
            else:
                aligned1.append('-')
                aligned2.append(seq2[j-1])
                j -= 1

        aligned_seq1 = ''.join(reversed(aligned1))
        aligned_seq2 = ''.join(reversed(aligned2))

        return aligned_seq1, aligned_seq2, score_matrix[n][m]

    def align_multiple_sequences(self, method: str = "clustal") -> List[str]:
        """
        多重序列比对

        参数:
            method: 比对方法 ('clustal', 'mafft', 'muscle')

        返回:
            比对后的序列列表
        """
        if not self.sequences:
            logger.error("没有可用的序列数据")
            return []

        logger.info(f"使用{method}方法进行多重序列比对")

        # 这里可以集成外部比对工具
        # 目前返回原始序列（实际应用中应调用比对工具）
        aligned_sequences = [seq.sequence for seq in self.sequences]

        # 简单示例：将所有序列填充到相同长度
        max_len = max(len(seq.sequence) for seq in self.sequences)
        aligned_sequences = [
            seq.sequence + '-' * (max_len - len(seq.sequence))
            for seq in self.sequences
        ]

        logger.info(f"完成多重序列比对，序列长度: {max_len}")
        return aligned_sequences

    def create_distance_matrix(self) -> List[List[float]]:
        """
        创建距离矩阵

        返回:
            距离矩阵（二维列表）
        """
        if not self.sequences:
            logger.error("没有可用的序列数据")
            return []

        n = len(self.sequences)
        matrix = [[0.0] * n for _ in range(n)]

        logger.info(f"创建 {n}x{n} 距离矩阵")

        for i in range(n):
            for j in range(i, n):
                if i == j:
                    matrix[i][j] = 0.0
                else:
                    distance = self.calculate_pairwise_distance(
                        self.sequences[i].sequence,
                        self.sequences[j].sequence
                    )
                    matrix[i][j] = distance
                    matrix[j][i] = distance

        self.distance_matrix = matrix
        return matrix

    def neighbor_joining(self, distance_matrix: List[List[float]], labels: List[str]) -> Dict:
        """
        邻接法（Neighbor-Joining）构建系统发育树

        参数:
            distance_matrix: 距离矩阵
            labels: 序列标签列表

        返回:
            树的字典表示
        """
        # 简化的NJ算法实现
        # 注意：这是简化版本，完整的NJ算法更复杂

        n = len(labels)
        if n < 2:
            logger.error("至少需要2条序列才能构建树")
            return {}

        logger.info(f"使用邻接法构建系统发育树（{n}个序列）")

        # 这里实现一个简化的树结构
        # 实际应用中应该使用专门的树库（如Bio.Phylo）
        tree_structure = {
            "type": "tree",
            "method": "neighbor_joining",
            "nodes": labels.copy(),
            "edges": []
        }

        # 简化的树构建逻辑
        # 实际NJ算法需要计算Q矩阵和迭代合并节点

        return tree_structure

    def upgma(self, distance_matrix: List[List[float]], labels: List[str]) -> Dict:
        """
        UPGMA（非加权组平均法）构建系统发育树

        参数:
            distance_matrix: 距离矩阵
            labels: 序列标签列表

        返回:
            树的字典表示
        """
        n = len(labels)
        logger.info(f"使用UPGMA法构建系统发育树（{n}个序列）")

        # 简化的UPGMA实现
        tree_structure = {
            "type": "tree",
            "method": "upgma",
            "nodes": labels.copy(),
            "edges": []
        }

        return tree_structure

    def print_sequence_stats(self):
        """打印序列统计信息"""
        if not self.sequences:
            logger.warning("没有可用的序列数据")
            return

        print("\n" + "="*60)
        print("序列统计信息")
        print("="*60)

        for i, seq in enumerate(self.sequences, 1):
            print(f"{i:3d}. {seq.id:<20} 长度: {seq.length:6d} bp  "
                  f"GC含量: {seq.gc_content():5.1f}%  "
                  f"类型: {'DNA' if seq.is_dna() else 'RNA' if seq.is_rna() else 'Unknown'}")

        total_length = sum(seq.length for seq in self.sequences)
        avg_gc = sum(seq.gc_content() for seq in self.sequences) / len(self.sequences)

        print("-"*60)
        print(f"总计: {len(self.sequences)} 条序列, 总长度: {total_length} bp")
        print(f"平均GC含量: {avg_gc:.1f}%")
        print("="*60)

def main():
    """主函数"""
    parser = argparse.ArgumentParser(description='遗传进化分析 - 系统发育树构建')
    parser.add_argument('input', help='输入FASTA文件路径')
    parser.add_argument('-o', '--output', default='phylogenetic_tree.txt',
                       help='输出文件路径（默认: phylogenetic_tree.txt）')
    parser.add_argument('-m', '--method', choices=['nj', 'upgma'], default='nj',
                       help='建树方法: nj=邻接法, upgma=UPGMA法（默认: nj）')
    parser.add_argument('-v', '--visualize', action='store_true',
                       help='生成树的可视化图')
    parser.add_argument('--check-deps', action='store_true',
                       help='只检查依赖库，不运行分析')

    args = parser.parse_args()

    # 检查依赖
    check_dependencies()

    if args.check_deps:
        print("所有依赖库已安装")
        return

    # 创建分析器实例
    analyzer = PhylogeneticAnalyzer()

    try:
        # 读取序列
        sequences = analyzer.read_fasta(args.input)

        if not sequences:
            logger.error("没有读取到有效的序列")
            return

        # 打印统计信息
        analyzer.print_sequence_stats()

        # 创建距离矩阵
        distance_matrix = analyzer.create_distance_matrix()

        if not distance_matrix:
            logger.error("无法创建距离矩阵")
            return

        # 构建系统发育树
        labels = [seq.id for seq in sequences]

        if args.method == 'nj':
            tree = analyzer.neighbor_joining(distance_matrix, labels)
            method_name = "邻接法 (Neighbor-Joining)"
        else:
            tree = analyzer.upgma(distance_matrix, labels)
            method_name = "UPGMA法"

        # 保存结果
        with open(args.output, 'w') as f:
            f.write(f"# 系统发育树分析结果\n")
            f.write(f"# 输入文件: {args.input}\n")
            f.write(f"# 建树方法: {method_name}\n")
            f.write(f"# 序列数量: {len(sequences)}\n")
            f.write(f"# 生成时间: {__import__('datetime').datetime.now()}\n\n")

            f.write("树结构:\n")
            f.write(str(tree))

            f.write("\n\n序列信息:\n")
            for i, seq in enumerate(sequences, 1):
                f.write(f"{i}. {seq.id}: {seq.length} bp, "
                       f"GC={seq.gc_content():.1f}%\n")

        logger.info(f"分析结果已保存到: {args.output}")

        # 可视化
        if args.visualize:
            try:
                import matplotlib.pyplot as plt

                # 简单的距离矩阵热图
                fig, axes = plt.subplots(1, 2, figsize=(12, 5))

                # 距离矩阵热图
                im = axes[0].imshow(distance_matrix, cmap='viridis', aspect='auto')
                axes[0].set_title('序列距离矩阵')
                axes[0].set_xlabel('序列索引')
                axes[0].set_ylabel('序列索引')
                plt.colorbar(im, ax=axes[0])

                # GC含量条形图
                gc_contents = [seq.gc_content() for seq in sequences]
                seq_names = [seq.id[:15] + '...' if len(seq.id) > 15 else seq.id
                            for seq in sequences]

                axes[1].barh(range(len(gc_contents)), gc_contents)
                axes[1].set_yticks(range(len(gc_contents)))
                axes[1].set_yticklabels(seq_names)
                axes[1].set_xlabel('GC含量 (%)')
                axes[1].set_title('序列GC含量')

                plt.tight_layout()

                # 保存图像
                output_image = args.output.replace('.txt', '.png')
                if output_image == args.output:
                    output_image = 'phylogenetic_analysis.png'

                plt.savefig(output_image, dpi=150)
                plt.close()

                logger.info(f"可视化结果已保存到: {output_image}")

            except ImportError as e:
                logger.warning(f"无法生成可视化: {e}")
                logger.info("请确保已安装matplotlib库")

    except Exception as e:
        logger.error(f"分析过程中出错: {e}")
        sys.exit(1)

if __name__ == '__main__':
    main()
