% due to the stochastic nature of NMF algorithm, we use Brunet et al's
% method to select model especially for the rank k. The ref is
% Jean-Philippe Brunet. Metagenes and molecular pattern discovery using
% matrix factorization. PANS, 2004
% by QJL 20210811


clc;
clear;

path='D:\Work_njust1\DefineBiotype\Reanalysis_discovery_sample\1tbss_feature\';
OfileRes=[path,'ress_fea_data_age_gender_orgFA.mat'];
load(OfileRes );
data=norMF;

iters=100; % check whether trend to convegent 20181212
[row,col]=size(data); % row stands features, and col stands samples 

option.algorithm='sparsenmf2nnqp'; % set which MNF to factorize data matrix, is equivalent to vsmf (t1=1, t2=1) and we set the same value of alpha and lambda as those of vsmf when the first running time.

% use top feature number# method to select features into clustering
option.propertyName='number';
option.propertyValue=floor(0.2*row); % get the top 1% feature into clustering, too small

k=[2:8]; % 3; % set how many ranks we need to
% k=3; % for plot figure
% with Dr.Lu 20191028, compute k=1 is nonsence.

kl=length(k);
ccc=zeros(1,kl);
Wrs=zeros(col,col,kl);
Caves=zeros(col,col,kl);
AC={};
YC={};
indA={};
indY={};
T={};
A={};
for jj=1:kl
    % connectivity matrix C
    C=zeros(col,col); % col is sample size
    for ii=1:iters
        fprintf('**** The rank=%d, %dth NMF run!\n',k(jj),ii);
        % perform bi-clustering
        [Aorig, ACluster,YCluster,indACluster,indYCluster,Xout,Aout,Yout,numIter,tElapsed,finalResidual]=biCluster(data,k(jj),option);
        AC{jj}(:,ii)=ACluster; % vector, feature pattern
        YC{jj}(:,ii)=YCluster; % vector, feature pattern
        indA{jj}(:,ii)=indACluster; % vector, feature pattern
        indY{jj}(:,ii)=indYCluster; % vector, feature pattern
        A{jj}{ii}=Aorig; % feature dimensonality * ranks (matrix), tesing sample        
        % caculate connectivity matrix
        temp=connect_matrix(YCluster,indYCluster);
        C=C+temp;
    end

    Cave=C./iters; % average connectivity matrix over many clustering runs
    % mask=Cave; % donot need to transform distance or similarity
    % mask(mask~=0)=1;  % donot need to transform distance or similarity
    % Cave=(1-Cave).*mask;  % donot need to transform distance or similarity

    Z=linkage(Cave,'average'); % Cave need distance matrix
%     dendrogram(Z);
%     Y=triu_matrix_vector(Cave); % write by QJL or we can use squareform
%     with tovector setting
    Y=squareform(Cave,'tovector');
    [c, D]=cophenet(Z,Y);
    ccc(jj)=corr(1-Y',D','type','Pearson');
    T{jj}=cluster(Z,'maxclust',k(jj)); % accoding to the number of ranks
    [On,Wr] = reorder_mod(Cave,T{jj});
%     figure
%     imagesc(Wr);
    Wrs(:,:,jj)=Wr;
    Caves(:,:,jj)=Cave;
end
% save(['RessAgeGender_sparsenmf2nnqp_iters',num2str(iters),'.mat'],'Wrs','Caves','ccc','T','AC','YC','indA','indY','A','-v7.3');