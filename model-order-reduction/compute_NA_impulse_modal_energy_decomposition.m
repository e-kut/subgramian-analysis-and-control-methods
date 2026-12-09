function [SG,rSG] = compute_NA_impulse_modal_energy_decomposition(B,C,V,...
    W,D)

% Квадратичная форма на матрице корреляций левых собственных векторов
n = size(V,1);
CorrSquareForm = zeros(n,n,size(B,2));
cW = conj(W);
trW = W.';
trBcW = B.' * cW;
trWB = trW * B;
for i = 1:n
    trbcwi = trBcW(:,i);
    for j = 1:n
        trwjb = trWB(j,:);
        CorrSquareForm(i,j,:) = trbcwi .* trwjb.';
    end
end
% Конец вычисления квадратичной формы на матрице корреляций

sdidj = conj(D) + D.'; % lambda_i^{*} + lambda_j
Cauchy = -1 ./ sdidj; % матрица Коши
SG = zeros(n,n,size(B,2),size(C,1));
for nc = 1:size(C,1) % цикл по номерам выходов
    % матрица Грама системы правых собственных векторов
    Gramm = V' * C(nc,:).' * C(nc,:) * V;
    
    % cкалярная часть бесконечного субграмиана наблюдаемости
    S = Gramm .* Cauchy;
    S_reshaped = reshape(S,size(S,1),size(S,2),1);
 
    % бесконечная энергия парных модальных компонент импульсных 
    % характеристик каналов вход-выход
    SG(:,:,:,nc) = CorrSquareForm .* S_reshaped;
end

% относительный вклад пары мод в бесконечную энергию импульсных 
% характеристик по каждому каналу
rSG = real(SG ./ sum(SG,[1,2]));
end

