function [lin_base, quad_base] = nonlinear_portreit_precalc(A, B, C, N, t)
    fprintf('--- Начало предрасчета базовых траекторий ---\n');
    tic    
    n = size(A, 1);
    n_out = size(C, 1); % Количество выходов
    n_in = size(B, 2);  % Количество входов
    Nt = length(t);
    t = t(:).'; % Строка [1 x nt]

    % 1. Спектральное разложение (не зависит от входов/выходов)
    [V, D_mat] = eig(A);
    D = diag(D_mat);
    W = (V \ eye(n))'; 

    % 2. Быстрый предрасчет спектральных коэффициентов для MIMO
    % c_spectr имеет размер [n_out x n], b_spectr имеет размер [n x n_in]
    c_spectr = C * V;         
    b_spectr = W' * B;        
    N_spectr = W' * N * V; % [n x n]

    % Предрасчет чистых экспонент по времени [n x nt]
    exp_D_t = exp(D * t); 

    % =========================================================================
    % ЧАСТЬ 1: Расчет LIN_BASE [n x nt x n_out x n_in]
    % =========================================================================
    eMi_12_mat = zeros(n, Nt);
    idx_d0 = abs(D) < 1e-12;
    if any(idx_d0)
        eMi_12_mat(idx_d0, :) = repmat(t, sum(idx_d0), 1);
    end
    idx_d_not0 = ~idx_d0;
    if any(idx_d_not0)
        eMi_12_mat(idx_d_not0, :) = (exp_D_t(idx_d_not0, :) - 1) ...
            ./ D(idx_d_not0);
    end
    
    CkRiBl_tensor = reshape(c_spectr.', [n, 1, n_out, 1]) .* ...
        reshape(b_spectr, [n, 1, 1, n_in]);
    eMi_12_tensor = reshape(eMi_12_mat, [n, Nt, 1, 1]);
    lin_base = CkRiBl_tensor .* eMi_12_tensor;

    % =========================================================================
    % ЧАСТЬ 2: Расчет QUAD_BASE [n x n x nt x n_out x n_in]
    % =========================================================================
    quad_base = zeros(n, n, Nt, n_out, n_in); 
    
    CkRiN_tensor = reshape(c_spectr.', [n, 1, n_out]) .* ...
        reshape(N_spectr, [n, n, 1]);

    % Оптимизированный цикл по j
    for j = 1:n
        dj = D(j);
        exp_dj_t = exp_D_t(j, :); 
        
        eMj_13_j = zeros(n, Nt);
        di = D;
        diff_D_local = di - dj;
        idx_equal_j = abs(diff_D_local) < 1e-12;
        idx_diff_j  = ~idx_equal_j;
        
        if any(idx_diff_j)
            di_d = di(idx_diff_j);
            idx_di0 = abs(di_d) < 1e-12; 
            idx_dj0 = abs(dj) < 1e-12; 
            idx_both_not0 = ~(idx_di0 | idx_dj0);
            sub_diff_indices = find(idx_diff_j);
            
            if any(idx_di0)
                target = sub_diff_indices(idx_di0);
                eMj_13_j(target, :) = (exp_dj_t - 1 - dj*t) ./ (dj^2);
            end
            if any(idx_dj0)
                target = sub_diff_indices(idx_dj0);
                eMj_13_j(target, :) = (exp_D_t(target, :) - 1 - ...
                    di_d(idx_dj0)*t) ./ (di_d(idx_dj0).^2);
            end
            if any(idx_both_not0)
                target = sub_diff_indices(idx_both_not0); 
                di_n0 = di_d(idx_both_not0);
                term1 = exp_D_t(target, :) ./ (di_n0 .* (di_n0 - dj));
                term2 = exp_dj_t ./ (dj * (dj - di_n0));
                term3 = 1 ./ (di_n0 * dj); 
                eMj_13_j(target, :) = term1 + term2 + term3;
            end
        end
        
        if any(idx_equal_j)
            sub_eq_indices = find(idx_equal_j); 
            di_e = di(idx_equal_j);
            idx_di0 = abs(di_e) < 1e-12; 
            idx_di_not0 = ~idx_di0;
            if any(idx_di0)
                target = sub_eq_indices(idx_di0); 
                eMj_13_j(target, :) = repmat((t.^2)/2, length(target), 1);
            end
            if any(idx_di_not0)
                target = sub_eq_indices(idx_di_not0); 
                di_n0 = di_e(idx_di_not0);
                eMj_13_j(target, :) = (di_n0 .* t .* exp_D_t(target, :) ...
                    - exp_D_t(target, :) + 1) ./ (di_n0.^2);
            end
        end
        
        CkRiN_j = CkRiN_tensor(:, j, :); % [n x 1 x n_out]
        b_spectr_j = b_spectr(j, :); % [1 x n_in]
        coeff_mimo_j = reshape(CkRiN_j, [n, 1, n_out, 1]) .* ...
            reshape(b_spectr_j, [1, 1, 1, n_in]);
        eMj_tensor_j = reshape(eMj_13_j, [n, Nt, 1, 1]);
        quad_base(:, j, :, :, :) = coeff_mimo_j .* eMj_tensor_j; 
    end
    
    fprintf('Предрасчет завершен успешно за: '); toc
    fprintf('---------------------------------------\n');
end