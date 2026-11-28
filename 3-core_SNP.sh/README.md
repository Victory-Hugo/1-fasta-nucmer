# 流程

1. 首先，获得了一个完整的vcf.gz文件，将其转为二等位文件。
2. 然后，将**二等位文件**进行QC。
   1. 去除缺失率大于99%（--max-missing 0.99）的位点，被称为core genome。
   2. core genome: for **PCA**。
   3. 去除**indel**获得SNP。
3. 进行PCA分析等。
4. 不要删除`Final_csv_files`中的文件，可以用来直接生成`fasta`文件。非常快。


