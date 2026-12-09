function sysr = modal_truncation(sys,order,method,options,OptimalityType,...
    ReplacementModeType)

    % sys - исходная система в пространстве состояний (фнукция ss) или 
    % структура, содержащая матрицы (A, B, C)-представления системы в 
    % пространстве состояний.
    %
    % order - желаемый размер редуцированной системы.
    %
    % method - метод начальной оценки занчимости мод: 
    %          method = "DominantPoles" - оценка на основе доминантных
    %          полюсов
    %          method = "EigenModalInteractions" - оценка на основе
    %          собственных модальных взаимодействий (метод субграмианов)
    %
    % options - cell-массив с двумя ячейками:
    %           options{1} = alpha - коэффициент учёта переходной
    %           характеристики в целевой фукнции (0 - не учитывается, 0.5 -
    %           учитывается в равных пропорциях с импульсной
    %           характеристикой, 1 - учитывается только переходная
    %           характеристика.
    %           options{2} = T - горизонт интегрирования переходной
    %           характеристики.
    %
    % OptimalityType - задать значение "local" для построение локально
    % оптимальной редуцированной системы; задать значение "off" для
    % построения редуцированной системы по начальному приближению.
    %
    % ReplacementModeType - задаёт типы мод которые допустимо менять друг
    % с другом при построении локально оптимальной редуцированной системы. 
    % Если значение Matched - заменяются только однотипные моды
    % (апериодические на апериодические, колебательные на колебательные).
    % Если значение Mixed - допускается замена мод разного типа (например,
    % две апериодические на одну колебательную).
    %
    % sysr - редуцированная системы в пространстве состояний.
    
    A = sys.A;
    B = sys.B;
    C = sys.C;
    
    [V,D] = eig(A);
    D = diag(D);
    W = inv(V).';
    
    n = size(A,1);
    
    if exist("options","var")
        alpha = options{1};
        T = options{2};
    else
        alpha = 0.5;
        T = 4 / min(abs(real(D)));
    end
    
    % Оценка степени значимости мод
    mode_estimate = zeros(1,n);
    if method == "DominantPoles" % на основе доминантных полюсов
        for k = 1:n
            mode_estimate(k) = norm(C*V(:,k)*W(:,k)'*B) / abs(real(D(k)));
        end
        [~,DP_sort_idx] = sort(mode_estimate,'descend');
        saved_idx_modes = DP_sort_idx(1:order);
        
        % Замыкаем множество сохраняемых мод по комплексному сопряжению
        saved_idx_modes = complex_closure(D, DP_sort_idx, saved_idx_modes);
    end
    
    if method == "EigenModalInteractions" % по собственным взаимодействиям
        [~,rSG,~,rSTG] = compute_modal_energy_decomposition(B,C,V,W,D,T);
        for k = 1:n
            mode_estimate(k) = sum((1-alpha)*rSG(k,k,:,:) + ...
                alpha*rSTG(k,k,:,:),[3,4]);
        end
        [~,EMI_sort_idx] = sort(mode_estimate,'descend');
        init_saved_idx_modes = EMI_sort_idx(1:order);

        % Замыкаем множество сохраняемых мод по комплексному сопряжению
        init_saved_idx_modes = complex_closure(D, EMI_sort_idx, ...
            init_saved_idx_modes);

        % Находим номера удаляемых мод
        mask = true(1, n);
        mask(init_saved_idx_modes) = false;
        init_removed_idx_modes = find(mask);
        
        if exist("OptimalityType","var")
            if OptimalityType == "local"

            TargetArray = (1-alpha)*rSG + alpha*rSTG;
            
            % Формируем cell-массив блоков колебательных и апериодических 
            % индексов
            
            err = eps(max(abs(D))); % допуск на учет численной погрешности
            % 1. Номера колебательных мод
            oscillatory_id = find(abs(imag(D)) > err);
            
            % 2. Номера апериодических мод
            aperiodic_id = find(abs(imag(D)) <= err);
            
            % 3. Формируем блоки
            blocks = {};
            count = 0;
            for i = 1:2:length(oscillatory_id)
                count = count + 1;
                % колебательные индексы образуют пары:
                blocks{count} = oscillatory_id([i i+1]);
            end
            for i = 1:length(aperiodic_id)
                count = count + 1;
                % апериодические индексы входят по одиночке:
                blocks{count} = aperiodic_id(i);
            end
            
            % 4. Поиск номеров ячеек в blocks, содержащих индексы из 
            % init_removed_idx_modes
            has_target = cellfun(@(blk) any(ismember(blk, ...
                init_removed_idx_modes)), blocks);
            b_idx = find(has_target);
            
            % Поиск локального минимума суммы элементов подматрицы
            [~,removed_idx,~,~] = find_min_subarray(TargetArray, ...
                length(init_removed_idx_modes),blocks,ReplacementModeType,...
                init_removed_idx_modes,b_idx);
            saved_idx_modes = 1:n;
            saved_idx_modes(removed_idx) = [];
            end

            if OptimalityType == "off"
                saved_idx_modes = init_saved_idx_modes;
            end
        end
    end
    
    % Построение редуцированной модели заданного размера
    Wred = W(:,saved_idx_modes);
    Vred = V(:,saved_idx_modes);
    Ared = Wred.' * A * Vred;
    Bred = Wred.'*B;
    Cred = C*Vred;
    sysr = ss(Ared,Bred,Cred,[]);
    
    function closed_set = complex_closure(D, full_set, closed_set)
        err = eps(max(abs(D))); % допуск для учета погрешности вычислений
        dend = D(closed_set(end));
        if imag(dend) ~= 0
            dend1 = D(closed_set(end-1));
            o = dend - conj(dend1);
            if abs(o) > err
                closed_set = [closed_set full_set(length(closed_set)+1)];
            end
        end
    end

end