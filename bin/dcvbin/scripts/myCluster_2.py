import numpy as np
from sklearn.cluster import KMeans
#from sklearn_extra.cluster import KMedoids
from sklearn import metrics
from sklearn.metrics import silhouette_score,davies_bouldin_score,normalized_mutual_info_score,adjusted_rand_score,fowlkes_mallows_score
from tqdm import tqdm,trange
from Bio import SeqIO
import argparse
parser = argparse.ArgumentParser(description="用于特征聚类:vaefeatures_dir、label_dir、fasta_dir、bins_dir")
parser.add_argument('-vd','--vaefeatures_dir',type=str,help="指定vae特征输出路径")
parser.add_argument('-ld','--label_dir',type=str,help="指定标签输出路径")
parser.add_argument('-fd','--fasta_dir',type=str,help="指定fasta文件路径")
parser.add_argument('-bd','--bins_dir',type=str,help="指定分箱结果路径")
parser.add_argument('-cvf','--cluster_num',type=str,help="分箱个数路径")
args = parser.parse_args()

with open(args.cluster_num, "r", encoding="UTF-8") as f:
    number = int(f.read().strip())
feature_path = args.vaefeatures_dir # 特征路径

feature_data = np.load(feature_path)
with open(args.fasta_dir) as fasta:
    records = list(SeqIO.parse(fasta, "fasta"))
if len(records) == 0 or len(feature_data) != len(records):
    raise ValueError("DCVBin requires one feature row per FASTA contig")

kmeans = KMeans(n_clusters=min(max(number, 1), len(records)), n_init=50)
labels = kmeans.fit_predict(feature_data)
bins = {}
with open(args.label_dir, "w", encoding="UTF-8") as label_file:
    for record, label in zip(records, labels):
        label_file.write(f"{label}\n")
        bins.setdefault(label, []).append(record)

for bin_number, contigs in sorted(bins.items()):
    SeqIO.write(contigs, f"{args.bins_dir}/bin{bin_number}.fasta", "fasta")


# ########################## 内部指标计算 ##########################
# # 计算内部指标需要传入两个文件一个是特征文件，一个是预测的标签文件
# def target(feature_Path,predLabel_Path):
#     # 加载特征数据
#     feature_data = np.load(feature_Path)

#     # 加载标签文件
#     with open(predLabel_Path ,'r',encoding='UTF-8') as f:
#         lines = f.read().splitlines()
#     silhouette_avg = silhouette_score(feature_data, lines)
#     dbi = davies_bouldin_score(feature_data,lines)

#     print("***内部指标***\n""轮廓系数：%f\nDBI指数：%f\n" %(silhouette_avg,dbi))    

# # 轮廓系数 [-1,1]值越大越好
# # DBI指数 0到正无穷，值越小越好
# f_path = "/media/ubuntu/abc/csm/myBertNew/mydata/SRR952674/usage/srr952674_unknownfeaturesxiuzheng.npy"
# l_path = "/media/ubuntu/abc/csm/myBertNew/mydata/SRR952674/usage/srr952674_unknownpredxiuzheng_num.txt"
# target(f_path,l_path)       


########################### f1,nmi等指标计算 ##########################
#################################################################

# from sklearn.metrics import silhouette_score,davies_bouldin_score,normalized_mutual_info_score,adjusted_rand_score,fowlkes_mallows_score
# #打开txt文件并读取其中的内容
# with open("/media/ubuntu/abc/csm/ablabtion_lab/sim5g/sim5g_final3_prediction.txt", 'r') as f: # 预测标签
#     content = f.read()

# with open("/media/ubuntu/abc/csm/ablabtion_lab/sim5g/sim5gover2k_real_label.txt", 'r') as fd: # 真实标签
#     contentd = fd.read()
# # 将内容按行拆分，并保存为列表
# label_pred = content.splitlines() # 预测标签
# label_true = contentd.splitlines() # 真实标签
# accuracy=metrics.accuracy_score(label_true, label_pred)
# f1=metrics.f1_score(
#           label_true, label_pred, average="macro", zero_division=0
#       )
# precision=metrics.precision_score(
#             label_true, label_pred, average="macro", zero_division=0
#         )
# recall=metrics.recall_score(
#             label_true, label_pred, average="macro", zero_division=0
#         )

# ari = adjusted_rand_score(label_true, label_pred)
# nmi = normalized_mutual_info_score(label_true, label_pred)
# fmi = fowlkes_mallows_score(label_true, label_pred)
# print("*** Pred results ***\n""acc:%f\nf1:%f\npre:%f\nrecall:%f\nari:%f\nnmi:%f\nfmi:%f\n" %(accuracy,f1,precision,recall,ari,nmi,fmi))

