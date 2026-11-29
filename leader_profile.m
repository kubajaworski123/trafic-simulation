 function [xL, vL] = leader_profile(t, v0, dv, b, a, t_start, t_hold, x0)
% LEADER_PROFILE  Ruch lidera kolumny podczas krótkotrwałego hamowania:
%   1) jazda ze stałą prędkością v0 do chwili t_start,
%   2) hamowanie ze stałym opóźnieniem b aż do prędkości v0 - dv,
%   3) jazda z prędkością v0 - dv przez czas t_hold,
%   4) przyspieszanie ze stałym przyspieszeniem a z powrotem do v0,
%   5) dalej jazda ze stałą prędkością v0.
%
% Wejście:
%   t       - wektor chwil czasu [s] (stały krok)
%   v0      - prędkość początkowa [m/s]
%   dv      - o ile lider zwalnia [m/s]
%   b       - opóźnienie podczas hamowania [m/s^2] (liczba dodatnia)
%   a       - przyspieszenie podczas powrotu do v0 [m/s^2]
%   t_start - chwila rozpoczęcia hamowania [s]
%   t_hold  - jak długo lider jedzie z obniżoną prędkością [s]
%   x0      - położenie lidera w chwili t = 0 [m]
%
% Wyjście:
%   xL, vL  - położenie [m] i prędkość [m/s] lidera (wektory kolumnowe)

    t = t(:);

    % chwile, w których zmienia się faza ruchu
    t1 = t_start;          % początek hamowania
    t2 = t1 + dv / b;      % koniec hamowania
    t3 = t2 + t_hold;      % początek przyspieszania
    t4 = t3 + dv / a;      % powrót do v0

    vL = zeros(size(t));
    for n = 1:length(t)
        if t(n) < t1
            vL(n) = v0;
        elseif t(n) < t2
            vL(n) = v0 - b * (t(n) - t1);
        elseif t(n) < t3
            vL(n) = v0 - dv;
        elseif t(n) < t4
            vL(n) = v0 - dv + a * (t(n) - t3);
        else
            vL(n) = v0;
        end
    end

    % Położenie to całka z prędkości. Prędkość jest kawałkami liniowa,
    % więc metoda trapezów daje dobry wynik
    xL = x0 + cumtrapz(t, vL);
end
