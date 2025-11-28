% predict testing sample into subtype group
% option.algorithm='sparsenmf2nnqp'; Note, this prediction is based on sparsenmf2nnqp algorithm
% accoding to A (basis matrix) to calculate Y coefficient (namely, mapping testing sample into feature space)
% and accoding the Y (sample) 's bicluster method, we can easily get the
% testing sample's label (The largest coefficient in the i-th column of Y indicates the cluster this data point belongs to. 
% The reason is that if the data poinnts are mainly composed with the same basis vectores, they ).
% by QJL 20210811
% note, this code also can predict vsmf (when t1=1, t2=1)
% YCluster and indYCluster also required, when processing multi-center of clusters due to runing many bi-cluster times
% indY
% YC
% A % cell matrix
% input vars: k- factorization number
% indY and YC - training data's label, and label's location
% A- basis matrix
% iters- repeat runing times of bi-cluster
% output vars: Ttesting- the label of testing sample

clc;
clear;

train_path='D:\Work_njust1\DefineBiotype\Reanalysis_discovery_sample\4biclustering_brunct_sparsenmf2nnqp\RessAgeGender_sparsenmf2nnqp_iters100.mat';
load(train_path);


test_path='D:\Work_njust1\DefineBiotype\Reanalysis_discovery_sample\1tbss_feature\ress_fea_data_age_gender_orgFA_validation.mat';
load(test_path);
testdata=norMF;
clear norMF

[inu id]=max(ccc);
k=id; % best component number, k+1



iters=size(YC{1,1},2); %100,  check whether trend to convegent 20181212
[row,col]=size(testdata); % row stands features, and col stands samples 


% % vsmf's default parmaters
% optionDefault.alpha2=1;
% optionDefault.alpha1=0.01;
optionDefault.lambda2=1;
optionDefault.lambda1=0.1;
C=zeros(col,col); % col is sample size
traingsample=size(indY{1,1},1);
totals=traingsample+col;
Ct=zeros(totals,totals);

for ii=1:iters
    fprintf('**** The %dth factorization data!\n',ii);
    Ar=A{1,k}{1,ii};  % sepecial case of A (basis matrix), get A basis matrix under the best k number
    Ats=Ar'*testdata;
    I2=optionDefault.lambda2.*eye(k+1);
    H2=Ar'*Ar+I2;
    G2=optionDefault.lambda1-Ats;
    testExtr=NNQPActiveSet(H2,G2);  % check this function'value whether is change round to round.
    testExtr=max(testExtr,0);  % project into clustering feature space
    
%     check final residual
    XfitPrevious=Inf;
    XfitThis=Ar*testExtr;
    fitRes=matrixNorm(XfitPrevious-XfitThis);
    XfitPrevious=XfitThis;
    curRes=norm(testdata-XfitThis,'fro'); % check this value
    fprintf('**** The residual is %f.\n',curRes); % this part is non value 20200329
    
    % cluster testExtr ref NMFCluster fucntion
    [C1,indCluster]=max(testExtr,[],1);  
    indCluster=indCluster';
    option.reorder=1;
    if option.reorder
        [indClusterSorted,ind]=sort(indCluster);
    end
    
%     calculate testing sample's association coefficient
    temp=connect_matrix(indClusterSorted,ind); % check YCluster and indYCluster's value
    C=C+temp;
%     calculate testing and training samples' association coefficient
    ind=ind+traingsample; % contact testing sample into the end of the vector
    indY1=[indY{1,k}(:,ii);ind]; % check the values of testExtrout, indClusterSorted, indCluster
    YC1=[YC{1,k}(:,ii);indClusterSorted]; % check the values of testExtrout, indClusterSorted, indCluster
    temp1=connect_matrix(YC1,indY1);
    Ct=Ct+temp1;    
end
% Cave=C./iters; % average connectivity matrix over many clustering runs 
% Z=linkage(Cave,'average'); % Cave need distance matrix
% Y=squareform(Cave,'tovector');
% [c, D]=cophenet(Z,Y);
% ccc=corr(1-Y',D','type','Pearson');
% T=cluster(Z,'maxclust',k+1); % accoding to the number of ranks, the final label
% [On,Wr] = reorder_mod(Cave,T);


% for traininng and testing samples
Cave=Ct./iters; % average connectivity matrix over many clustering runs 
Z=linkage(Cave,'average'); % Cave need distance matrix
Y=squareform(Cave,'tovector');
[c, D]=cophenet(Z,Y);
ccc=corr(1-Y',D','type','Pearson');
T=cluster(Z,'maxclust',k+1); % accoding to the number of ranks, the final label
[On,Wr] = reorder_mod(Cave,T);
Ttesting=T(traingsample+1:end);
imagesc(Wr);
save(['test_label_sparsenmf2nnqp_iters',num2str(iters),'.mat'],'Ttesting','ccc','Cave','indY1','YC1');