% Формируем ss-представление исходной системы из ранее сохранённых данных
clear all
load("ieee68_(ABC)_system.mat",'A','B','C');
sys = ss(A,B,C,[]);

% Вычисляем редуцированную систему
alpha = 0.5; % коэффициент учёта переходной характеристики в целевой фукнции
T = 20; % горизонт интегрирования переходной характеристики
options = {alpha,T};
sysr = modal_truncation(sys,50,"EigenModalInteractions",options,"local",...
    "Matched");

% Срвнение полной и редуцированной системы
t = 0:0.01:20;

step_full = step(sys,t);
impulse_full = impulse(sys,t);

step_reduce = real(step(sysr,t));
impulse_reduce = real(impulse(sysr,t));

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



