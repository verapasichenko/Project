%% Запуск всего итогового проекта
clear; clc; close all;

disp('=== Общая часть OFDM ===');
main_base;

disp('=== Вариант 5: снижение PAPR ===');
main_variant5;

disp('=== Проект успешно завершён ===')