function [STG, rSTG] = calc_interaction_energy_matrix(lin, quad, t)
    % lin, quad — массивы размера [n x nt x n_out x n_input]
    % t — вектор времени [1 x nt] или [nt x 1]
    
    n = size(lin, 1);
    Nt = size(lin, 2);
    n_out = size(lin, 3);
    n_in = size(lin, 4);
    
    % Шаг интегрирования по времени
    dt = t(2) - t(1);
    
    % Полный массив траекторий во времени: размер [n x nt x n_out x n_in]
    X = lin + quad;
    
    X_pages = reshape(X, [n, Nt, n_out * n_in]);
    X_transposed = permute(X_pages, [2, 1, 3]); 
    
    % [nt x n x (n_out * n_in)]
    X_conj_transposed = conj(X_transposed);
    
    % [n x n x (n_out * n_in)]
    STG_pages = pagemtimes(X_pages, X_conj_transposed) * dt;
    STG = reshape(STG_pages, [n, n, n_out, n_in]);
    
    % --- РАСЧЕТ ОТНОСИТЕЛЬНОЙ ЭНЕРГИИ ВЗАИМОДЕЙСТВИЯ ---
    % sum(STG, [1, 2]) находит полную энергию в каждом канале
    % [1 x 1 x n_out x n_in]
    rSTG = real(STG ./ sum(STG, [1, 2]));

    % Меняем местами вход и выход для согласованности с импульсной
    % характеристикой (SG, rSG)
    STG = permute(STG,[1,2,4,3]);
    rSTG = permute(rSTG,[1,2,4,3]);
end