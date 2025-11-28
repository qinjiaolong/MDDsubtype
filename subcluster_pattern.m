% dig subcluster feature pattern, using after
% selectionModel_brunet_qjl_for_feature
% by QJL 20181219


function [feap]=subcluster_pattern(T,spa,ACluster,indACluster,YCluster,indYCluster)
    % feap -- return feature size * 1, which marks which cluster
    % corresponding to which features
    % T -- cluster label
    % spa --- threshold for frequency e.g. 0.9
    % ACluster --- from NMF, iters * feature dimension (each iter, which feature corresponding to which cluster),2D
    % indACluster ---- from NMF, iters * feature dimension (which corresponding to ACluster, indicate original feature space), 2D
    % YCluster -------- from NMF, iters * sample size, 2D
    % indYCluster ------- from NMF , iters * sample size (sample ID in original order), 2D
    
    % for example: [feap]=subcluster_pattern(T{1},0.9,AC{1},indA{1},YC{1},indY{1});

    s=length(T); % sample size
    FL=max(max(indACluster)); % revised by qjl 20210819
%     C=zeros(s*(s-1)/2,size(ACluster,1)); % sample assignment relationship and feature dimension
    C=zeros(s*(s-1)/2,FL); % sample assignment relationship and feature dimension

    L=size(ACluster,2); % the number of iters, which should be equal to YCluster's cluster number

    for ii=1:L  % iters number
        temp=YCluster(:,ii); % each sample's cluster label
        cs=unique(temp); % {1 2 3} cluster label
        tempY=indYCluster(:,ii); % sample's orignial location
        tempA=indACluster(:,ii); % feature in this iter
        tt=ACluster(:,ii); % feature's label
        for jj=1:length(cs) % each iter running
            indT=find(temp==cs(jj));        
            indY=sort(tempY(indT)); % ascending order
            id=sample2cluster(s,indY);
            indA=tempA(find(tt==cs(jj)));
%             C(id,indA)=C(id,indA)+1; % NOTE, check, need to revised
            for kk=1:length(indA)
                C(id,indA(kk))= C(id,indA(kk))+1;                 
            end
        end
    end
    % normalized C
    C=C./L;
    
%     feap=zeros(size(ACluster,1),1);
    feap=zeros(FL,1);
    cs=unique(T);
    for ii=1:length(cs)
       temp=find(T==cs(ii)); % sample
       id=sample2cluster(length(T),temp);
       tempF=C(id,:); % get feature frequency
       for jj=1:FL
          if ~isempty(find(tempF(:,jj)>=spa)) % if at least one element's value >= spa, this col will be mark to feature pattern
             feap(jj)=cs(ii);          
          end        
       end
    end
end