function M = column_metrics(X, V, v0, min_gap)
% COLUMN_METRICS  Liczy metryki opisujące reakcję każdego auta w kolumnie
% na hamowanie lidera.
%
% Wejście:
%   X, V     - wyniki z simulate_column (kolumna 1 to lider)
%   v0       - prędkość początkowa kolumny [m/s]
%   min_gap  - próg zderzenia [m]
%
% Wyjście: struktura M, każde pole to wektor o długości n_cars
% (element i dotyczy auta nr i):
%   speed_drop - spadek prędkości: v0 - min v [m/s]
%   gap_min    - najmniejszy odstęp do poprzednika [m]
%   collision  - true, jeśli auto zderzyło się z poprzednikiem
%                (odstęp spadł do min_gap lub poniżej)
%
% Jeśli zderzyło się któreś z aut wcześniej w kolumnie, to dalszy ruch
% aut za nim jest nieokreślony (NaN). Wtedy ich metryki ustawiamy na NaN.

    n_cars = size(X, 2) - 1;

    M.speed_drop = zeros(1, n_cars);
    M.gap_min    = zeros(1, n_cars);
    M.collision  = false(1, n_cars);

    for i = 1:n_cars
        v   = V(:, i+1);                % prędkość auta i
        gap = X(:, i) - X(:, i+1);      % odstęp do poprzednika

        % zderzenie tego auta: odstęp spadł do progu min_gap lub poniżej
        M.collision(i) = any(gap <= min_gap);

        % zderzenie wcześniej w kolumnie: ruch tego auta jest nieokreślony
        if any(isnan(v)) && ~M.collision(i)
            M.speed_drop(i) = NaN;
            M.gap_min(i)    = NaN;
            continue;
        end

        % po zderzeniu wartości są NaN; min pomija NaN
        M.speed_drop(i) = v0 - min(v);
        M.gap_min(i)    = min(gap);
    end
end
