function [SG,rSG,STG,rSTG] = compute_modal_energy_decomposition(B,C,V,W,D,T)
% B - матрица входа
% C - матрица выхода
% V - матрица правый собственных векторов-столбцов матрицы динамики
% W - матрица левый собственных векторов-столбцов матрицы динамики
% D - вектор собственных значений матрицы динамики
% T - горизонт интегрирования для переходной характеристики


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
pdidj = conj(D) * D.'; % lambda_i^{*} * lambda_j
Cauchy = -1 ./ sdidj; % матрица Коши
M1 = (exp(sdidj*T)-1) ./ (pdidj.*sdidj);
M2 = (exp(conj(D)*T)-1) ./ (pdidj.*conj(D));
M3 = (exp(D.'*T)-1) ./ (pdidj.*D.');
M4 = T ./ pdidj;
M = M1 - M2 - M3 + M4;
SG = zeros(n,n,size(B,2),size(C,1));
STG = zeros(n,n,size(B,2),size(C,1));
for nc = 1:size(C,1) % цикл по номерам выходов
    % матрица Грама системы правых собственных векторов
    Gramm = V' * C(nc,:).' * C(nc,:) * V;
    
    % cкалярная часть бесконечного субграмиана наблюдаемости
    S = Gramm .* Cauchy;
    
    % cкалярная часть конечного субграмиана наблюдаемости
    ST = Gramm .* M;

    S_reshaped = reshape(S,size(S,1),size(S,2),1);
    ST_reshaped = reshape(ST,size(ST,1),size(ST,2),1);

    % бесконечная энергия парных модальных компонент импульсных 
    % характеристик каналов вход-выход
    SG(:,:,:,nc) = CorrSquareForm .* S_reshaped;

    % конечная энергия парных модальных компонент переходных характеристик 
    % каналов вход-выход
    STG(:,:,:,nc) = CorrSquareForm .* ST_reshaped;
end

% относительный вклад пары мод в бесконечную энергию импульсных 
% характеристик по каждому каналу
rSG = real(SG ./ sum(SG,[1,2]));

% относительный вклад пары мод в конечную энергию переходных характеристик 
% по каждому каналу
rSTG = real(STG ./ sum(STG,[1,2]));

end

