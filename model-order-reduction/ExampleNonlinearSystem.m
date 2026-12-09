% Формируем структуру с матрицами исходной системы из сохранённых данных
clear all
sys_struct = load("nonlinear_kundur",'A','B','B_step','C','N');

% Вычисляем редуцированную систему
alpha = 0.5; % коэффициент учёта переходной характеристики в целевой фукнции
t = 0:0.01:8; % временная сетка интегрирования переходной характеристики
options = {alpha,t};
sysr_struct = nonlinear_modal_truncation(sys_struct,50,...
    "EigenModalInteractions",options);

% Формируем ситемы в пространстве состояний

% для импульсной характеристики
sys_puls = ss(sys_struct.A, sys_struct.B, sys_struct.C, []); % полная
sysr_puls = ss(sysr_struct.A, sysr_struct.B, sysr_struct.C, []); % редуцированная

% для переходной характеристики
sys_step = ss(sys_struct.A + sys_struct.N, sys_struct.B_step, ...
    sys_struct.C, []); % полная
sysr_step = ss(sysr_struct.A + sysr_struct.N, sysr_struct.B_step, ...
    sysr_struct.C, []); % редуцированная

% Срвнение полной и редуцированной системы
step_full = step(sys_step,t);
impulse_full = impulse(sys_puls,t);

step_reduce = real(step(sysr_step,t));
impulse_reduce = real(impulse(sysr_puls,t));

i = 1; % номер входа
o = 1; % номер выхода

figure
plot(t, impulse_full(:,o,i),t,impulse_reduce(:,o,i))
title('Импульсная характеристика')
legend('полная система', 'редуцированная система')

figure
plot(t, step_full(:,o,i),t,step_reduce(:,o,i))
title('Переходная характеристика')
legend('полная система', 'редуцированная система')



