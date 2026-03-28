function wedge_shock_solver()
% WEDGE_SHOCK_SOLVER
%   Solves the symmetric wedge problem:
%     1->2: right-running initial shock (lower surface)
%     1->3: left-running  initial shock (upper surface)  [symmetric: M2=M3]
%     2->4: reflected shock off lower wall
%     3->5: reflected shock off upper wall
%   Finds the intersection of the two reflected shocks via
%   pressure-deflection polars.
%
%   Plot shows:
%     - Freestream polar (M1, centered at origin)
%     - Reflected polar A (M2, centered at +delta1)
%     - Reflected polar B (M3, centered at -delta1)
%     - Correct intersection point

    gamma = 1.4;

    fprintf('\n=== Wedge Shock Reflection & Intersection Solver ===\n\n');
    M1     = input('Freestream Mach number M1     : ');
    delta1 = input('Wedge half-angle delta1 [deg] : ');
    fprintf('\n');

    % ── STEP 1: Initial shocks off wedge tip (symmetric) ─────────────────────
    beta_12 = beta_from_M_delta(M1, delta1, gamma);
    [M2, p2_p1] = post_shock(M1, beta_12, delta1, gamma);
    M3    = M2;
    p3_p1 = p2_p1;

    fprintf('Initial shocks (1->2 and 1->3, symmetric):\n');
    fprintf('  beta_12 = %.4f deg\n', beta_12);
    fprintf('  M2 = M3 = %.4f\n',    M2);
    fprintf('  p2/p1   = %.5f\n\n',  p2_p1);

    % ── STEP 2: Wall reflections ──────────────────────────────────────────────
    % Reflected shock must re-deflect flow by delta1 back to wall-parallel
    beta_24 = beta_from_M_delta(M2, delta1, gamma);
    [M4, p4_p2] = post_shock(M2, beta_24, delta1, gamma);
    p4_p1 = p4_p2 * p2_p1;
    M5    = M4;
    p5_p1 = p4_p1;

    fprintf('Reflected shocks (2->4 and 3->5, symmetric):\n');
    fprintf('  beta_24 = %.4f deg\n', beta_24);
    fprintf('  M4 = M5 = %.4f\n',    M4);
    fprintf('  p4/p1   = %.5f\n\n',  p4_p1);

    % ── STEP 3: Build polars ─────────────────────────────────────────────────
    % Freestream polar (M1) — centered at (0, 1)
    [r1_pos, d1_pos] = build_polar(M1, gamma, +1);
    [r1_neg, d1_neg] = build_polar(M1, gamma, -1);

    % Reflected polar A (M2) — centered at state 2: (delta1, p2/p1)
    % Both branches, scaled by p2/p1, shifted by +delta1
    [r2_pos, d2_pos] = build_polar(M2, gamma, +1);
    [r2_neg, d2_neg] = build_polar(M2, gamma, -1);
    r2_pos = r2_pos * p2_p1;   d2_pos = d2_pos + delta1;
    r2_neg = r2_neg * p2_p1;   d2_neg = d2_neg + delta1;

    % Reflected polar B (M3) — centered at state 3: (-delta1, p3/p1)
    [r3_pos, d3_pos] = build_polar(M3, gamma, +1);
    [r3_neg, d3_neg] = build_polar(M3, gamma, -1);
    r3_pos = r3_pos * p3_p1;   d3_pos = d3_pos - delta1;
    r3_neg = r3_neg * p3_p1;   d3_neg = d3_neg - delta1;

    % ── STEP 4: Find intersection ─────────────────────────────────────────────
    % The physically relevant branches are:
    %   Polar A negative branch (d2_neg): goes from +delta1 toward 0 and left
    %   Polar B positive branch (d3_pos): goes from -delta1 toward 0 and right
    % These two branches cross near delta=0 at HIGH pressure (the upper crossing).
    % We want the crossing with the HIGHEST pressure (not the spurious low one).

    d_lo = max(min(d2_neg), min(d3_pos));
    d_hi = min(max(d2_neg), max(d3_pos));

    if d_lo >= d_hi
        error('Polar branches do not overlap — check M1 and delta1.');
    end

    N = 10000;
    d_common  = linspace(d_lo, d_hi, N);
    rA_interp = interp1(d2_neg, r2_neg, d_common, 'linear', NaN);
    rB_interp = interp1(d3_pos, r3_pos, d_common, 'linear', NaN);

    diff_r = rA_interp - rB_interp;

    % Find ALL crossings, then pick the one with the highest pressure
    valid = ~isnan(diff_r);
    sc = find(diff(sign(diff_r)) ~= 0 & valid(1:end-1) & valid(2:end));

    if isempty(sc)
        error('No intersection found — polars may not cross for these inputs.');
    end

    % Refine all crossings and pick highest pressure
    d_ints = zeros(size(sc));
    p_ints = zeros(size(sc));
    for ii = 1:length(sc)
        k = sc(ii);
        f1 = diff_r(k); f2 = diff_r(k+1);
        d_ints(ii) = d_common(k) - f1*(d_common(k+1)-d_common(k))/(f2-f1);
        p_ints(ii) = interp1(d_common, rA_interp, d_ints(ii));
    end

    % Physical intersection: branches cross ABOVE p2/p1 baseline.
    % If multiple crossings, take the LOWEST pressure one above baseline
    % (that is the crossing of the two inward-sweeping branches).
    above_base = p_ints > p2_p1 * 1.01;
    if any(above_base)
        p_f = p_ints(above_base);
        d_f = d_ints(above_base);
        [~, best] = min(p_f);
        d_int = d_f(best);
        p_int = p_f(best);
    else
        [~, best] = max(p_ints);
        d_int = d_ints(best);
        p_int = p_ints(best);
    end

    fprintf('Intersection of reflected shocks:\n');
    fprintf('  delta_intersection = %.4f deg\n', d_int);
    fprintf('  p_int / p1         = %.5f\n\n',   p_int);

    % ── STEP 5: Plot ──────────────────────────────────────────────────────────
    figure('Color', 'w'); hold on; grid on;

    % Freestream polar (M1)
    plot(d1_pos, r1_pos, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
         'DisplayName', sprintf('Freestream polar (M_1=%.2f)', M1));
    plot(d1_neg, r1_neg, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
         'HandleVisibility', 'off');

    % Polar A: both branches
    plot(d2_pos, r2_pos, 'b--', 'LineWidth', 1.2, ...
         'DisplayName', 'Polar A+ (from state 2)');
    plot(d2_neg, r2_neg, 'b-',  'LineWidth', 2.5, ...
         'DisplayName', 'Polar A (reflected, from state 2)');

    % Polar B: both branches
    plot(d3_neg, r3_neg, 'r--', 'LineWidth', 1.2, ...
         'DisplayName', 'Polar B- (from state 3)');
    plot(d3_pos, r3_pos, 'r-',  'LineWidth', 2.5, ...
         'DisplayName', 'Polar B (reflected, from state 3)');

    % State markers
    plot( delta1, p2_p1, 'b.', 'MarkerSize', 20, ...
          'DisplayName', sprintf('State 2 (M_2=%.3f, p/p_1=%.3f)', M2, p2_p1));
    plot(-delta1, p3_p1, 'r.', 'MarkerSize', 20, ...
          'DisplayName', sprintf('State 3 (M_3=%.3f, p/p_1=%.3f)', M3, p3_p1));
    plot(0, 1, 'k.', 'MarkerSize', 14, ...
          'DisplayName', 'Freestream (state 1)');

    % Intersection
    plot(d_int, p_int, 'g*', 'MarkerSize', 16, 'LineWidth', 2, ...
         'DisplayName', sprintf('Intersection  p/p_1=%.3f,  \\delta=%.2f°', p_int, d_int));

    xline(0, 'k--', 'LineWidth', 0.8, 'HandleVisibility', 'off');

    xlabel('\delta  [deg]', 'FontSize', 13);
    ylabel('p / p_1  [-]', 'FontSize', 13);
    t = title(sprintf('Pressure-Deflection Polars  (M_1 = %.2f,  \\delta_1 = %.1f\\circ)', ...
                  M1, delta1), 'FontSize', 14);
    set(t, 'Color', 'k');
    legend('Location', 'north', 'FontSize', 9);
    % Auto-scale y to include intersection with margin
    y_top = max(p_int * 1.12, max([max(r2_neg) max(r3_pos)]) * 1.05);
    ylim([0.9, y_top]);

    % Summary
    fprintf('=== Summary ===\n');
    fprintf('  M1         = %.4f\n',   M1);
    fprintf('  delta1     = %.4f deg\n', delta1);
    fprintf('  M2 = M3    = %.4f\n',   M2);
    fprintf('  M4 = M5    = %.4f\n',   M4);
    fprintf('  p2/p1      = %.5f\n',   p2_p1);
    fprintf('  p4/p1      = %.5f\n',   p4_p1);
    fprintf('  p_int/p1   = %.5f  at delta = %.4f deg\n', p_int, d_int);
end

% ═══════════════════════════════════════════════════════════════════════════
function [r_vec, delta_vec] = build_polar(M1, gamma, sign_delta)
    mu        = asind(1/M1);
    beta_vec  = linspace(mu + 0.01, 90, 4000);
    Mn1_sq    = (M1 * sind(beta_vec)).^2;
    r_vec     = 1 + 2*gamma/(gamma+1) * (Mn1_sq - 1);
    num       = 2 * cotd(beta_vec) .* (Mn1_sq - 1);
    den       = M1^2 * (gamma + 1 - 2*sind(beta_vec).^2) + 2;
    delta_vec = sign_delta * atand(num ./ den);
    valid     = r_vec >= 1;
    r_vec     = r_vec(valid);
    delta_vec = delta_vec(valid);
end

% ═══════════════════════════════════════════════════════════════════════════
function beta = beta_from_M_delta(M, delta, gamma)
    mu    = asind(1/M);
    betas = linspace(mu + 0.01, 90, 8000);
    Mn2   = (M * sind(betas)).^2;
    num   = 2 * cotd(betas) .* (Mn2 - 1);
    den   = M^2 * (gamma + 1 - 2*sind(betas).^2) + 2;
    d_arr = atand(num ./ den);

    [d_max, idx_max] = max(d_arr);
    if abs(delta) > d_max
        error('delta=%.3f deg exceeds delta_max=%.3f deg for M=%.4f', ...
              abs(delta), d_max, M);
    end
    b_lo = mu + 0.01;
    b_hi = betas(idx_max);
    for iter = 1:200
        b_mid = 0.5*(b_lo + b_hi);
        Mn2_m = (M*sind(b_mid))^2;
        d_mid = atand(2*cotd(b_mid)*(Mn2_m-1) / (M^2*(gamma+1-2*sind(b_mid)^2)+2));
        if d_mid < abs(delta); b_lo = b_mid; else; b_hi = b_mid; end
        if (b_hi - b_lo) < 1e-10; break; end
    end
    beta = 0.5*(b_lo + b_hi);
end

% ═══════════════════════════════════════════════════════════════════════════
function [M2, p2_p1] = post_shock(M1, beta, delta, gamma)
    if nargin < 4; gamma = 1.4; end
    Mn1    = M1 * sind(beta);
    Mn2_sq = (1 + (gamma-1)/2*Mn1^2) / (gamma*Mn1^2 - (gamma-1)/2);
    M2     = sqrt(Mn2_sq) / sind(beta - delta);
    p2_p1  = 1 + 2*gamma/(gamma+1)*(Mn1^2 - 1);
end
