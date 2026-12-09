function sysr = nonlinear_modal_truncation(sys,order,method,options)

    % sys - структура, содержащая матрицы (A, B, C)-представления системы в 
    % пространстве состояний, и матрицы билинейных членов N.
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
    %           options{2} = t - временная сетка интегрирования переходной
    %           характеристики.
    %
    % sysr - матрицы редуцированной системы в пространстве состояний.
    
    A = sys.A;
    B = sys.B;
    C = sys.C;
    N = sys.N;
    B_step = sys.B_step;
    
    [V,D] = eig(A);
    D = diag(D);
    W = inv(V).';
    
    n = size(A,1);
    
    if exist("options","var")
        alpha = options{1};
        t = options{2};
    else
        alpha = 0.5;
        t = 0:0.01:8;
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
        [lin_base, quad_base] = nonlinear_portreit_precalc(A, B_step,C,...
            N, t);
        [~,rSTG] = calc_interaction_energy_matrix(lin_base, ...
            squeeze(sum(quad_base,2)), t);
        [~,rSG] = compute_NA_impulse_modal_energy_decomposition(B,C,V,W,D);
        for k = 1:n
            mode_estimate(k) = sum((1-alpha)*rSG(k,k,:,:) + ...
                alpha*rSTG(k,k,:,:),[3,4]);
        end
        [~,EMI_sort_idx] = sort(mode_estimate,'descend');
        saved_idx_modes = EMI_sort_idx(1:order);

        % Замыкаем множество сохраняемых мод по комплексному сопряжению
        saved_idx_modes = complex_closure(D, EMI_sort_idx,saved_idx_modes);
    end
    
    % Построение редуцированной модели заданного размера
    Wred = W(:,saved_idx_modes);
    Vred = V(:,saved_idx_modes);
    Ared = Wred.' * A * Vred;
    Nred = Wred.' * N * Vred;
    Bred = Wred.'*B;
    Bred_step = Wred.'*B_step;
    Cred = C*Vred;
    sysr.A = Ared;
    sysr.B = Bred;
    sysr.C = Cred;
    sysr.N = Nred;
    sysr.B_step = Bred_step;
    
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