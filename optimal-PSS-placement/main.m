% Инициализация
clear all

% --- IEEE 68 с PSS на G2,G9-G12 ---
load("ieee68_G2G9_G12.mat")
m = [12:15]; % критические моды (комплексно-сопряжённые должны идти следом)
gen = [1 3:8]; % номера генераторов, доступных для установки PSS
ng = length(gen); % максимальное количество одновременно устанавливаемых PSS
% ----------------------------

% Собственные значения и векторы
[V,D] = eig(A);
D = diag(D);
W = inv(V).';

% Формируем матрицы всевозможных сочетаний мест установки PSS
K = struct();
count = 0;
for size_k = 1:ng
    count = count + 1;
    K(size_k).K = nchoosek(gen,size_k);
end

% Расчёт оптимального расположения PSS
[Gramian,~] = find_optimal_placement(A,B,C_omega,V,W,D,K,m,"Gramian");
[Subgramian,~] = find_optimal_placement(A,B,C_omega,V,W,D,K,m,"Subgramian");
[PartGramian,~] = find_optimal_placement(A,B,C_omega,V,W,D,K,m,"PartialGramian");
[ModAn,~] = find_optimal_placement(A,B,C_omega,V,W,D,K,m,"ModalAnalysis");

% Срвнение оптимальных номеров генераторов
fun_table(Gramian,Subgramian,PartGramian,ModAn,'k')

