
conda activate BacDrop_Ont

cd /research/groups/ma1grp/home/zyu/work_2026/scRNA_longer_2_Feb/BacDrop_longR

bsub -P new -J new -n 2 -R "rusage[mem=8GB]" -eo new.err -oo new.out "
sh TS_linker_workflow.sh \
-o /research/groups/ma1grp/home/zyu/work_2026/scRNA_longer_2_Feb/BacDrop_longR/output_result \
-a /research/groups/ma1grp/home/zyu/work_2026/scRNA_longer_2_Feb/BacDrop_longR/appendix \
-p /research/groups/ma1grp/home/common/Nanopore_project/PM251113/scRNA-seq_10x_TS_Kp_Ef/LibraryA/20251114_1422_P2S-02829-A_PBG70674_0f198224/pod5_skip \
-l GCAATATCAGCACCAACAGAAAACTTGCCTGTCGCTCTATCTTC \
-c 30 \
-s libA
"


# -l GCAATATCAGCACCAACAGAAAACTTGCCTGTCGCTCTATCTTC \
# -c 30 \


