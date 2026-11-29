function [xF, vF] = heune_dde(h, xL, vL, xF_hist, vF_hist, gamma, mu, lambda, tau, min_gap)
% HEUNE_DDE  Rozwiązuje równanie modelu jazdy za liderem metodą Heuna
% ze stałym krokiem całkowania h:
%
%   a_F(t) = gamma * v_F(t)^mu * (v_L(t-tau) - v_F(t-tau)) / (x_L(t-tau) - x_F(t-tau))^lambda
%
% Wejście:
%   h                - krok całkowania [s], taki sam jak krok próbkowania xL i vL
%   xL, vL           - położenie [m] i prędkość [m/s] lidera w chwilach
%                      0, h, 2h, ..., (N-1)h
%   xF_hist, vF_hist - historia naśladowcy: położenie i prędkość w pierwszych
%                      m chwilach 0, h, ..., (m-1)h. Od chwili (m-1)h liczymy dalej.
%                      Historia musi sięgać co najmniej tau wstecz:
%                      m >= ceil(tau/h) + 1
%   gamma, mu, lambda, tau - parametry modelu (wymagane tau >= h)
%   min_gap          - próg zderzenia [m]: odstęp, przy którym uznajemy,
%                      że auta się zderzyły (pojazdy w modelu to punkty)
%
% Wyjście:
%   xF, vF - położenie i prędkość followera w tych samych chwilach co xL.
%            Jeśli dojdzie do zderzenia (bieżący odstęp <= min_gap), pierwsza
%            chwila z takim odstępem zostaje w wynikach, a dalsze wartości
%            są ustawiane na NaN.

    % wszystko jako wektory kolumnowe
    xL = xL(:);
    vL = vL(:);
    N = length(xL);
    m = length(xF_hist);

    % Opóźnienie w krokach: tau = (full_steps + step_part) * h, gdzie:
    % full_steps - liczba całkowita,
    % 0 <= step_part < 1.
    % Gdy tau nie jest wielokrotnością h, wartości opóźnione
    % interpolujemy liniowo między dwiema sąsiednimi próbkami.
    s = tau / h;
    if abs(s - round(s)) < 1e-9
        s = round(s);
    end
    full_steps = floor(s);
    step_part = s - full_steps;

    if full_steps < 1
        error('heune_dde: opóźnienie tau musi być >= h.');
    end
    if m < ceil(s) + 1
        error('heune_dde: historia jest za krótka - potrzeba co najmniej %d próbek.', ceil(s) + 1);
    end

    % Uzupełnienie historii wyników znanymi wartościami
    xF = zeros(N, 1);
    vF = zeros(N, 1);
    xF(1:m) = xF_hist(:);
    vF(1:m) = vF_hist(:);

    for n = m : N-1
        % Przyspieszenie w chwili t_n
        dx1 = tau_ago(xL, n, full_steps, step_part) - tau_ago(xF, n, full_steps, step_part);   % odstęp w chwili t_n - tau
        dv1 = tau_ago(vL, n, full_steps, step_part) - tau_ago(vF, n, full_steps, step_part);   % różnica prędkości w chwili t_n - tau
        a1  = acceleration(vF(n), dv1, dx1, gamma, mu, lambda);

        % Predyktor (krok Eulera)
        v_pred = vF(n) + h * a1;

        % Przyspieszenie w chwili t_{n+1}
        dx2 = tau_ago(xL, n+1, full_steps, step_part) - tau_ago(xF, n+1, full_steps, step_part);
        dv2 = tau_ago(vL, n+1, full_steps, step_part) - tau_ago(vF, n+1, full_steps, step_part);
        a2  = acceleration(v_pred, dv2, dx2, gamma, mu, lambda);

        % Korektor (średnia z początku i końca kroku)
        xF(n+1) = xF(n) + h/2 * (vF(n) + v_pred);
        vF(n+1) = vF(n) + h/2 * (a1 + a2);

        % Zderzenie: sprawdzamy odstęp. Ostatni krok (z odstępem
        % <= min_gap) zostaje w wynikach, dalsze wartości ustawiamy na NaN.
        if xL(n+1) - xF(n+1) <= min_gap
            xF(n+2:end) = NaN;
            vF(n+2:end) = NaN;
            return;
        end
    end
end


function y_op = tau_ago(y, n, full_steps, step_part)
% Wartość y w chwili t_n - tau, gdzie tau = (full_steps + step_part) * h.
% Interpolacja liniowa między próbkami n-full_steps oraz n-full_steps-1.
    if step_part == 0
        y_op = y(n-full_steps);
    else
        y_op = (1-step_part) * y(n-full_steps) + step_part * y(n-full_steps-1);
    end
end

function a = acceleration(v, dv, dx, gamma, mu, lambda)
% Prawa strona równania na a_F(t)
    a = gamma * max(v, 0)^mu * dv / dx^lambda;
end
