function [Pij,HPij] = pair_subgram(V,W,D,Q,ith,jth,type)

if exist('ith','var') == 0 || isempty(ith) == 1
    ith = 1:size(D,1);
end
if size(ith,1) > 1
ith = ith.';
end

if exist('jth','var') == 0 || isempty(jth) == 1
    jth = 1:size(D,1);
end
if size(jth,1) > 1
jth = jth.';
end
if exist('type','var') == 0 || isempty(type) == 1
    type = 'o';
end

% Грамиан наблюдаемости (по умолчанию)
if type == 'o'
    ni = 0;
    nj = 0;
    n = size(V,1);
    Wtr = W.';
    cW = conj(W);
    cVtr = V';
    cD = conj(D);
    Pij = zeros(n,n,length(ith),length(jth));
    for i = ith
        ni = ni + 1;
        cRitr = cW(:,i) * cVtr(i,:); % R_i^*
        cRitrQ = cRitr * Q;
        liplusD = cD(i) + D; % lambda_i^* + lambda_j
        for j = jth
            nj = nj + 1;
            Rj = V(:,j) * Wtr(j,:);
            Pij(:,:,ni,nj) = cRitrQ * Rj / liplusD(j);
        end
        nj = 0;
    end
end

% Грамиан управляемости (при указании переменной type = c)
if type == 'c'
    ni = 0;
    nj = 0;
    n = size(V,1);
    Wtr = W.';
    cW = conj(W);
    cVtr = V';
    cD = conj(D);
    Pij = zeros(n,n,length(ith),length(jth));
    for i = ith
        ni = ni + 1;
        Ri = V(:,i) * Wtr(i,:);
        RiQ = Ri * Q;
        liplusD = D(i) + cD; % lambda_i + lambda_j^*
        for j = jth
            nj = nj + 1;
            cRjtr = cW(:,j) * cVtr(j,:); % R_j^*
            Pij(:,:,ni,nj) = RiQ * cRjtr / liplusD(j);
        end
        nj = 0;
    end
end
Pij = -Pij;

% Эрмитова часть
for i = 1:size(Pij,3)
    for j = 1:size(Pij,4)
    HPij(:,:,i,j) = 0.5 * (Pij(:,:,i,j) + Pij(:,:,i,j)');
    end
end
end

