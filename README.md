# MDDsubtype
For MDD subtype work, the customized code and some results are provided below:
1. Data-driven identification of MDD subgroups
(1) Biclustering identification in discovery dataset
We used the script brunet_bicluster_regressAgeSex_sparsenmf2nnqp.m, and the corresponding results are saved in the file RessAgeGender_sparsenmf2nnqp_iters100.mat.
(2) Biclustering assignment in independent validation dataset
We used the script test_brunet_bicluster_regressAgeSex_sparsenmf2nnqp.m, and the results were saved in the file test_label_sparsenmf2nnqp_iters100.mat.
2. Subgroup characterization analysis
(1) White matter signature extraction
The script feature_pattern.m was used to extract white matter signature for each subgroup. The corresponding signatures were saved in the three files: label1_mean_FA_skeleton.nii, label2_mean_FA_skeleton.nii, and label3_mean_FA_skeleton.nii. 
3. Predicting antidepressant treatment outcomes across MDD subgroups
(1) Symptom-WM associations in discovery cohort
The script sCCA_pwr.Rm, which referenced the work of C. H. Xia et al. (Nat Commun, 2018).
(2) Subgroup-specific treatment outcome prediction
The algorithm used is the libsvm tool ( https://www.csie.ntu.edu.tw/~cjlin/libsvm/ ).

Due to the restricted nature of the dataset (imposed by privacy and ethical constraints), we cannot publicly share the clinical and imaging data.
