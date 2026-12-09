function [minSum, bestIndices,iter,flag] = find_min_subarray(M, k, blocks,...
    ReplacementModeType,s_elements,b_idx)
    % M - массив n x n х INP x OUT (набор из INP x OUT квадратных матриц n x n)
    % k - требуемый размер подматрицы
    % blocks - cell-массив блоков индексов, например: {[1,3], [2,5], 4, 6, 7}
    % s_elements - номера мод, образующих стартовое множество
    % b_idx - номера блоков, содержащих моды с номерами из s_elements
    % ReplacementModeType - задаёт типы мод которые допустимо менять друг
    % с другом. Если значение Matched - заменяются только однотипные моды
    % (апериодические на апериодические, колебательные на колебательные).
    % Если значение Mixed - допускается замена мод разного типа (например,
    % две апериодические на одну колебательную).
    
    N = size(M, 1);
    numBlocks = length(blocks);
    flag = 0;
    
    % -- Шаг 1. Валидация и генерация начального допустимого множества S --
    if exist("s_elements","var") && exist("b_idx","var")
        % если стартовое множество задано вручную -- используем его
        S = false(1, N);
        S(s_elements) = true;
        block_status = false(1, numBlocks);
        block_status(b_idx) = true; % true, если блок включен в S
    else
        % если стартовое множество не задано -- нужно набрать блоки так, 
        % чтобы суммарное количество индексов было ровно k. Используем 
        % простую случайную выборку блоков, пока не наберем k элементов.
        S = false(1, N);
        block_status = false(1, numBlocks); % true, если блок включен в S
    
        shuffled_block_idx = randperm(numBlocks);
        current_size = 0;
        for b_idx = shuffled_block_idx
            b_elements = blocks{b_idx};
            if current_size + length(b_elements) <= k
                S(b_elements) = true;
                block_status(b_idx) = true;
                current_size = current_size + length(b_elements);
            end
            if current_size == k, break; end
        end
    
        if current_size ~= k
            error(['Не удалось собрать начальное подмножество размера',...
                'k без разделения пар. Проверьте входные данные.']);
        end
    end
    
    maxIterations = 100;
    
    % --- Шаг 2. Основной цикл локального поиска ---
    for iter = 1:maxIterations
        improved = false;
        
        % Разделяем блоки на те, что внутри S, и те, что снаружи
        in_block_idx = find(block_status);
        in_block_indices = {};
        out_block_idx = find(~block_status);
        out_block_indices = {};
        % Одиночные блоки внутри
        for i = 1:length(in_block_idx)
            in_block_indices{end+1} = in_block_idx(i);
        end
        % Одиночные блоки снаружи
        for i = 1:length(out_block_idx)
            out_block_indices{end+1} = out_block_idx(i);
        end
        if ReplacementModeType == "Mixed"
            % Пары одиночных блоков внутри (дают суммарный размер 2)
            for i = 1:length(in_block_idx)
                for j = i+1:length(in_block_idx)
                    b1 = in_block_idx(i); b2 = in_block_idx(j);
                    if length(blocks{b1}) == 1 && length(blocks{b2}) == 1
                        in_block_indices{end+1} = [b1, b2];
                    end
                end
            end
            % Пары одиночных блоков снаружи (дают суммарный размер 2)
            for i = 1:length(out_block_idx)
                for j = i+1:length(out_block_idx)
                    b1 = out_block_idx(i); b2 = out_block_idx(j);
                    if length(blocks{b1}) == 1 && length(blocks{b2}) == 1
                        out_block_indices{end+1} = [b1, b2];
                    end
                end
            end
        end
        
        % Базовый вклад строк/столбцов всей матрицы в текущее множество S
        col_sums = sum(M(:, S, :, :), [2,3,4]);
        row_sums = sum(M(S, :, :, :), [1,3,4]).';
        base_contributions = col_sums + row_sums;
        
        best_delta = 0;
        best_in_block = -1;
        best_out_block = -1;
        
        % Перебираем блоки на замену
        for i = 1:length(in_block_indices)
            b_in_idx = in_block_indices{i};
            elements_in = [blocks{b_in_idx}];
            size_in = length(elements_in);
            
            for j = 1:length(out_block_indices)
                b_out_idx = out_block_indices{j};
                elements_out = [blocks{b_out_idx}];
                size_out = length(elements_out);
                
                % Ограничение: Мы можем менять блоки только ОДИНАКОВОГО размера,
                % чтобы общее количество индексов в S оставалось равным k
                if size_in ~= size_out
                    continue;
                end

                % Проверяем, чтобы группы блоков физически не пересекались 
                % (актуально для составных групп)
                if ~isempty(intersect(b_in_idx, b_out_idx))
                    flag = 1;
                    continue;
                end
                
                % Вычисляем точное изменение дельты для группы элементов
                % 1. Что привносит новый блок извне
                gain_from_out = sum(base_contributions(elements_out)) + ...
                    sum(M(elements_out, elements_out, :, :), "all");
                
                % 2. Что уносит с собой удаляемый блок
                loss_from_in = sum(base_contributions(elements_in)) - ...
                    sum(M(elements_in, elements_in, :, :), "all");
                
                % 3. Взаимное влияние удаляемого и добавляемого блоков
                cross_influence = sum(M(elements_out, elements_in, :, :),...
                    "all") + sum(M(elements_in, elements_out, :, :), "all");
                
                % Итоговое изменение суммы подматрицы
                delta = gain_from_out - loss_from_in - cross_influence;
                
                if delta < best_delta
                    best_delta = delta;
                    best_in_block = b_in_idx;
                    best_out_block = b_out_idx;
                end
            end
        end
        
        % Если нашли улучшающую рокировку блоков — выполняем её
        if best_delta < 0
            % Удаляем старый блок
            for b = best_in_block
                S(blocks{b}) = false;
                block_status(b) = false;
            end
            
            % Добавляем новый блок
            for b = best_out_block
            %elements_to_add = blocks{best_out_block};
                S(blocks{b}) = true;
                block_status(b) = true;
            end
            
            improved = true;
        end
        
        if ~improved
            break;
        end
    end
    
    bestIndices = find(S);
    minSum = sum(M(bestIndices, bestIndices, :, :), "all");
end