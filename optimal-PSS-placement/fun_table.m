function fun_table(s1,s2,s3,s4,fieldName)

structs = {s1, s2, s3, s4};
dataStr = strings(7, 4);
for c = 1:4
    for r = 1:7
        dataStr(r, c) = strjoin(string(structs{c}(r).(fieldName)), ", ");
    end
end

col0Title = "Количество PSS";
methods = ["Грамиан", "Субграмиан", "Частичный грамиан", "Модальный анализ"];
mainTitle = "Номера генераторов, для оптимального размещения PSS";

w0 = strlength(col0Title);
w = zeros(1, 4);
for c = 1:4
    w(c) = max([strlength(methods(c)); strlength(dataStr(:, c))]);
end

% Если общий заголовок шире суммы 4 колонок, равномерно расширяем их
methodsSpan = sum(w) + 3 * 3; % 3 разделителя " | " по 3 символа
if strlength(mainTitle) > methodsSpan
    extra = ceil((strlength(mainTitle) - methodsSpan) / 4);
    w = w + extra;
    methodsSpan = sum(w) + 3 * 3;
end

% Вспомогательная функция для центрирования текста
centerText = @(txt, width) pad(pad(txt, floor((width + strlength(txt))/2), ...
    'left'), width, 'right');

% --- Отрисовка таблицы в командном окне ---
sepFull  = repmat('-', 1, w0 + methodsSpan + 7);
sepMid   = sprintf('|-%s-|-%s-|', repmat('-', 1, w0), ...
    repmat('-', 1, methodsSpan));
sepCols  = sprintf('|-%s-|-%s-|-%s-|-%s-|-%s-|', ...
    repmat('-', 1, w0), repmat('-', 1, w(1)), repmat('-', 1, w(2)), ...
    repmat('-', 1, w(3)), repmat('-', 1, w(4)));

fprintf('\n%s\n', sepFull);
% Первая строка шапки (общая над 4 методами)
fprintf('| %s | %s |\n', repmat(' ', 1, w0), centerText(mainTitle, ...
    methodsSpan));
fprintf('%s\n', sepMid);
% Вторая строка шапки (названия колонок)
fprintf('| %s | %s | %s | %s | %s |\n', ...
    centerText(col0Title, w0), ...
    centerText(methods(1), w(1)), ...
    centerText(methods(2), w(2)), ...
    centerText(methods(3), w(3)), ...
    centerText(methods(4), w(4)));
fprintf('%s\n', sepCols);

% Строки с данными
for r = 1:7
    fprintf('| %s | %s | %s | %s | %s |\n', ...
        centerText(string(r), w0), ...
        centerText(dataStr(r, 1), w(1)), ...
        centerText(dataStr(r, 2), w(2)), ...
        centerText(dataStr(r, 3), w(3)), ...
        centerText(dataStr(r, 4), w(4)));
end
fprintf('%s\n\n', sepFull);
end

