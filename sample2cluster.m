% sample's relationship transform cluster relationship
% by QJL 20181219


function [id]=sample2cluster(S,indY);
    % id ---- return find id number
    % S ----- sample size
    % indY ----  which sample should to transform

    % S=209;
    % indY=[3,7,8,9,10];

    indYn=nchoosek(indY,2);
    indS=nchoosek([1:S],2);
    L=size(indYn,1);
    id=zeros(L,1);

    for ii=1:L
        % find 1st one
        t1=find(indS(:,1)==indYn(ii,1));
        temp=indS(t1,:);
        % find 2nd one
        t2=find(temp(:,2)==indYn(ii,2));
        id(ii)=t1(1)+t2-1;    
    end

end