# HomFam
python tools/summarize.py -i learnMSA_pub_homfam competition_pub_homfam \
--average-replicas --all \
--tools learnMSA learnMSA_struct clustalo famsa mafft muscle_super5 t-coffee kalign \
--barplots --barplot_title "HomFam" --barplot_fontsize 12 --barplot_label_y 0.5 \
--barplot_tool_names tools/tool_names.txt

# HomFam LDDT
python tools/summarize.py -i learnMSA_pub_homfam competition_pub_homfam \
--average-replicas --all \
--tools learnMSA learnMSA_struct clustalo famsa mafft muscle_super5 t-coffee kalign \
--scatterplot_lddt lddt_fm lddt_muscle_conf \
--barplot_title "HomFam" --barplot_fontsize 12 --no_memory_labels \
--barplot_tool_names tools/tool_names.txt

# extHomFam
python tools/summarize.py -i learnMSA_pub_ext_homfam competition_pub_ext_homfam \
--average-replicas --all \
--tools learnMSA learnMSA_struct clustalo famsa mafft_dpparttree muscle_super5 \
--barplots --barplot_title "extHomFam" --barplot_fontsize 12 --barplot_label_y 0.51 \
--barplot_tool_names tools/tool_names.txt

# LearnMSA embeddings vs 3Di
python tools/summarize.py -i learnMSA_pub_homfam \
--average-replicas --all --all-struct-scores \
--barplots --barplot_title "Embeddings vs 3Di (HomFam)" --barplot_fontsize 12 \
--barplot_tool_names tools/tool_names.txt

# Homfam 3Di
python tools/summarize.py -i learnMSA_pub_homfam competition_pub_homfam \
--average-replicas --all --all-struct-scores \
--tools learnMSA learnMSA_struct mafft mafft_3Di \
--barplots --barplot_title "HomFam 3Di Benchmark" --barplot_fontsize 12 \
--barplot_tool_names tools/tool_names.txt \
--barplot_output plots/homfam_3di.pdf

# AFDB Clusters
python tools/summarize.py -i learnMSA_pub_afdb_clusters competition_pub_afdb_clusters \
--average-replicas --all \
--tools learnMSA learnMSA_struct famsa foldmason muscle_3d muscle_3d_super7 \
--scatterplot_lddt lddt_fm lddt_muscle_conf \
--barplot_title "AFDB Clusters" --barplot_fontsize 12 --no_memory_labels \
--barplot_tool_names tools/tool_names_pdb.txt --lddt_runtime_labels \
--marker_groups 'learnMSA_struct|foldmason|muscle_3d.*'

# AFDB Max Cluster
python tools/summarize.py -i learnMSA_pub_afdb_max_cluster competition_pub_afdb_max_cluster \
--average-replicas --all \
--scatterplot_lddt lddt_fm lddt_muscle_conf \
--barplot_title "AFDB Max Cluster (35k)" --barplot_fontsize 12 --no_memory_labels \
--barplot_tool_names tools/tool_names_pdb.txt --lddt_runtime_labels \
--marker_groups 'learnMSA_struct|foldmason|muscle_3d.*'

# Homologous embeddings
python tools/summarize.py -i reuse_learnMSA_struct learnMSA_pub_homfam \
--average-replicas --all --fixed_order --all \
--tools learnMSA_struct_reuse050 learnMSA_struct_reuse070 learnMSA_struct_reuse080 \
learnMSA_struct_reuse090 learnMSA_struct_reuse095 learnMSA_struct \
--runtime_line \
--scatterplot_lddt --barplot_title "Homologs share embeddings" --barplot_fontsize 12 \
--no_memory_labels \
--barplot_tool_names tools/tool_names_homolog_emb.txt

# learnMSA size scaling (alignment depth)
for score in SP-Score TC lddt_muscle; do
python tools/summarize_size_scaling.py --run learnMSA_scale \
--tools learnMSA learnMSA_struct --score $score \
--plot --title "learnMSA Size Scaling" --fontsize 12 \
--tool_names tools/tool_names.txt \
--output plots/learnMSA_scale_$score.pdf
done

# emitter temperature
python tools/summarize.py -i learnMSA_afdb_clusters_train_emitT_decode competition_pub_afdb_clusters_train \
--all \
--scatterplot_lddt lddt_fm lddt_muscle_conf \
--barplot_title "3Di emitter temperature" --barplot_fontsize 12 --no_memory_labels \
--barplot_tool_names tools/tool_names.txt \
--marker_groups 'learnMSA.*'
