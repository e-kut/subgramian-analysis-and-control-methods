function [OptimalPlacement,ObjectiveFunctionValue] = ...
    find_optimal_placement(A,B,C_omega,V,W,D,K,m,method)
% B - матрица входа
% С - матрица наблюдения частот роторов генераторов
% V - матрица правых собственных векторов-столбцов матрицы динамики
% W - матрица левых векторов-столбцов матрицы динамики
% K - всевозможные сочетания номеров генераторов, доступных для установки
% PSS
% m - номера критических мод
% method - метод определения оптимального расположения PSS:
%          method = "Gramian" - на основе полного грамиана
%          method = "Subgramian" - на основе субграмианов
%          method = "PartialGramian" - на основе частичного грамиана
%          method = "ModalAnalysis" - на основе модального анализа

ng = length(K);
if method == "Gramian"
    % Вычисляем след грамиана для системы с одним входом, положение 
    % которого меняется (k - номер генератора, через который управляем 
    % системой)
    tPck = [];
    for k = 1:size(B,2)
        Bk = B(:,k);
        Ck = C_omega(k,:);
        Pc = lyap(A,Bk * Bk.');
        tPck(k) = sum(diag(Ck * Pc * Ck.'));
    end
    
    for size_k = 1:ng
        % Вычисляем сумму следов грамианов для различных сочетаний входов 
        % (мест установки PSS)
        stPc = [];
        for k = 1:size(K(size_k).K,1)
            stPc(k) = sum(tPck(K(size_k).K(k,:)));
        end
        
        % Находим максимальную сумму следов, и определяем сочетание входов,
        % соответствующее этой сумме
        [val,id] = max(stPc);
        opt_gen_gram(size_k).k = K(size_k).K(id,:);
        object_fun_val(size_k) = val;
    end
    OptimalPlacement = opt_gen_gram;
    ObjectiveFunctionValue = object_fun_val;
end

if method == "Subgramian"
    % Вычисляем след субграмианов критических мод для всевозможных положений 
    % входа
    tPcki = [];
    object_fun_val = [];
    for k = 1:size(B,2)
        Bk = B(:,k);
        Ck = C_omega(k,:);
        c = 0;
        for i = 1:2:length(m)
            c = c + 1;
            [~,Pckij] = pair_subgram(V,W,D,Bk * Bk.',m(i:i+1),[],'c');
            tPcki(k,c) = (sum(diag(Ck * real(sum(Pckij,[3,4])) * Ck.')));
        end
    end
    
    for size_k = 1:ng
        % Вычисляем сумму следов субграмианов для различных сочетаний входов 
        % (мест установки PSS)
        stPcki = [];
        for k = 1:size(K(size_k).K,1)
            stPcki(k,:) = sum(tPcki(K(size_k).K(k,:),:),1);
        end
    
        % Нормируем сумму следов субграмианов на максимум в пределах каждого
        % колебания
        nstPcki = stPcki ./ max(abs(stPcki));
    
        % Минимизируем по набору колебаний
        min_j = min(abs(nstPcki),[],2);
    
        % Максимизируем по набору генераторов
        [val,id] = max(min_j);
        opt_gen_subgram(size_k).k = K(size_k).K(id,:);
        object_fun_val(size_k) = val;
    end
    OptimalPlacement = opt_gen_subgram;
    ObjectiveFunctionValue = object_fun_val;
end

if method == "PartialGramian" 
    % Вычисляем след парных субграмианов критических мод для всевозможных 
    % положений входа
    tPcki = [];
    object_fun_val = [];
    for k = 1:size(B,2)
        Bk = B(:,k);
        Ck = C_omega(k,:);
        [~,Pckij] = pair_subgram(V,W,D,Bk * Bk.',m,m,'c');
        tPcki(k) = sum(diag(Ck * real(sum(Pckij,[3,4])) * Ck.'));
    end
    
    for size_k = 1:ng
        % Вычисляем сумму следов субграмианов для различных сочетаний входов 
        % (мест установки PSS)
        stPcki = [];
        for k = 1:size(K(size_k).K,1)
            stPcki(k) = sum(tPcki(K(size_k).K(k,:)));
        end
    
        % Максимизируем по набору генераторов
        [val,id] = max(stPcki);
        opt_gen_partgram(size_k).k = K(size_k).K(id,:);
        object_fun_val(size_k) = val;
    end
    OptimalPlacement = opt_gen_partgram;
    ObjectiveFunctionValue = object_fun_val;
end

if method == "ModalAnalysis"
    % Минимаксная задача
    o_factor = C_omega(1:size(B,2),:) * V(:,m(1:2:end)); % фактор наблюдаемости
    c_factor = W(:,m(1:2:end)).' * B; % фактор управляемости
    COPF = abs(o_factor .* c_factor.');
    object_fun_val = [];
    for size_k = 1:ng
        % Вычисляем сумму факторов участия для различных сочетаний входов
        sCOPF = [];
        for k = 1:size(K(size_k).K,1)
            sCOPF(k,:) = sum(COPF(K(size_k).K(k,:),:),1);
        end
        % Нормируем
        nsCOPF = sCOPF./max(sCOPF);
        % Минимизируем по набору колебаний
        min_j = min(nsCOPF,[],2);
        % Максимизируем по набору генераторов
        [val,id] = max(min_j);
        opt_gen_modan(size_k).k = K(size_k).K(id,:);
        object_fun_val(size_k) = val;
    end
    OptimalPlacement = opt_gen_modan;
    ObjectiveFunctionValue = object_fun_val;
end

end

