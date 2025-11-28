% get feature pattern
% by QJL 20210819
% D:\Work_njust1\DefineBiotype\Reanalysis_discovery_sample\2vsmf_alpha_lamda_tunning\result_linux\write_pattern.m
clear;
clc;

pa=['D:\Work_njust1\DefineBiotype\Reanalysis_discovery_sample\4biclustering_brunct_sparsenmf2nnqp\'];
matpa=['D:\Work_njust1\DefineBiotype\Reanalysis_discovery_sample\1tbss_feature\'];
refpa=['D:\Work_njust1\DefineBiotype\Reanalysis_discovery_sample\1tbss_feature\stats\'];

load([pa,'RessAgeGender_sparsenmf2nnqp_iters100.mat']);
% load('label_T4.mat'); %T
[value rankcl]=max(ccc);
[feap]=subcluster_pattern(T{rankcl},1,AC{rankcl},indA{rankcl},YC{rankcl},indY{rankcl}); % rank=2 is best rank. feap inlcude the value 0,1,2. And 1 indicate label1, while 2 indicate label2.
save feap.mat feap
% write label1
load([matpa,'feature_FA_skeletonised.mat'],'MF','M0'); % norMF
M01=M0(:,1);
MF1=MF(:,1);  % original FA value
v1=182; v2=218; v3=182;
orig=zeros(v1*v2*v3,1);
orig(M01(find(feap==1)))=1;  % right get NMF feature, 1 cluster label
mp=single(reshape(orig,v1,v2,v3)); % write data
% write mp into image
[hdr, data]=read([refpa,'mean_FA_skeleton.nii']);
write(hdr,mp,'label1_mean_FA_skeleton.nii');

% write label2
load([matpa,'feature_FA_skeletonised.mat'],'MF','M0'); % norMF
M01=M0(:,1);
MF1=MF(:,1);  % original FA value
v1=182; v2=218; v3=182;
orig=zeros(v1*v2*v3,1);
orig(M01(find(feap==2)))=1;  % right get NMF feature, 2 cluster label
mp=single(reshape(orig,v1,v2,v3)); % write data
% write mp into image
[hdr, data]=read([refpa,'mean_FA_skeleton.nii']);
write(hdr,mp,'label2_mean_FA_skeleton.nii');


% write label3
load([matpa,'feature_FA_skeletonised.mat'],'MF','M0'); % norMF
M01=M0(:,1);
MF1=MF(:,1);  % original FA value
v1=182; v2=218; v3=182;
orig=zeros(v1*v2*v3,1);
orig(M01(find(feap==3)))=1;  % right get NMF feature, 2 cluster label
mp=single(reshape(orig,v1,v2,v3)); % write data
% write mp into image
[hdr, data]=read([refpa,'mean_FA_skeleton.nii']);
write(hdr,mp,'label3_mean_FA_skeleton.nii');


