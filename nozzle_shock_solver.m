function nozzle_shock_solver()
% NOZZLE_SHOCK_SOLVER
%   Asymmetric nozzle / channel shock intersection problem.
%
%   Geometry (from diagram):
%     Region 1: freestream M1, horizontal flow
%     Shock A (left-running,  lower wall angle theta2): 1 -> 2
%     Shock B (right-running, upper wall angle theta3): 1 -> 3
%     Shocks A and B meet at point E.
%     After intersection:
%       Shock C (transmitted lower): 2 -> 4'  (right-running)
%       Shock D (transmitted upper): 3 -> 4   (left-running)
%     Regions 4 and 4' are separated by a slip line.
%     Matching conditions: p4 = p4',  flow direction Phi4 = Phi4'
%
%   The intersection is found on the p-polar diagram:
%     Polar from state 2 (centered at -theta2 in absolute delta)
%     Polar from state 3 (centered at +theta3 in absolute delta)
%     Intersection gives p/p1 and Phi at the crossing.

    gamma = 1.4;

    fprintf('\n=== Asymmetric Nozzle Shock Intersection Solver ===\n');
    fprintf('Two wall angles produce shocks that intersect.\n\n');
    M1     = input('Freestream Mach number M1          : ');
    theta2 = input('Lower wall angle theta2 [deg]      : ');
    theta3 = input('Upper wall angle theta3 [deg]      : ');
    p1     = input('Freestream static pressure p1 [Pa] : ');
    fprintf('\n');

    % ── STEP 1: Initial shocks off walls ─────────────────────────────────────
    % Shock A: lower wall deflects flow UP by theta2  (left-running in diagram)
    %   Flow in region 2 is at +theta2 from horizontal
    beta_A = beta_from_M_delta(M1, theta2, gamma);
    [M2, p2_p1] = post_shock(M1, beta_A, theta2, gamma);

    % Shock B: upper wall deflects flow DOWN by theta3 (right-running)
    %   Flow in region 3 is at -theta3 from horizontal
    beta_B = beta_from_M_delta(M1, theta3, gamma);
    [M3, p3_p1] = post_shock(M1, beta_B, theta3, gamma);

    fprintf('--- Initial shocks ---\n');
    fprintf('  Shock A (lower, theta2=%.2f deg): beta=%.4f deg, M2=%.4f, p2/p1=%.5f, p2=%.2f Pa\n', ...
            theta2, beta_A, M2, p2_p1, p2_p1*p1);
    fprintf('  Shock B (upper, theta3=%.2f deg): beta=%.4f deg, M3=%.4f, p3/p1=%.5f, p3=%.2f Pa\n\n', ...
            theta3, beta_B, M3, p3_p1, p3_p1*p1);

    % ── STEP 2: Build polars for transmitted shocks ──────────────────────────
    % After the shocks cross at E:
    %   - Polar from state 2: shock C transmits into region 4'
    %     State 2 flow is at +theta2. Shock C deflects flow further downward
    %     (toward horizontal / slip line). So we want the branch going in the
    %     -delta direction from state 2's perspective.
    %     In absolute delta: centered at +theta2, branch going negative.
    %
    %   - Polar from state 3: shock D transmits into region 4
    %     State 3 flow is at -theta3. Shock D deflects flow upward.
    %     In absolute delta: centered at -theta3, branch going positive.

    % Build raw polars (relative delta from each state's flow direction)
    [r2_neg, d2_neg_rel] = build_polar(M2, gamma, -1);   % C going toward slip line
    [r2_pos, d2_pos_rel] = build_polar(M2, gamma, +1);   % other branch
    [r3_pos, d3_pos_rel] = build_polar(M3, gamma, +1);   % D going toward slip line
    [r3_neg, d3_neg_rel] = build_polar(M3, gamma, -1);   % other branch

    % Scale by upstream pressure ratio to get absolute p/p1
    r2_neg = r2_neg * p2_p1;   r2_pos = r2_pos * p2_p1;
    r3_pos = r3_pos * p3_p1;   r3_neg = r3_neg * p3_p1;

    % Shift to absolute delta (flow direction of each upstream region)
    d2_neg = d2_neg_rel + theta2;   % state 2 flow is at +theta2
    d2_pos = d2_pos_rel + theta2;
    d3_pos = d3_pos_rel - theta3;   % state 3 flow is at -theta3
    d3_neg = d3_neg_rel - theta3;

    % ── STEP 3: Find intersection ─────────────────────────────────────────────
    % Polar from state 2 (negative branch) sweeps from +theta2 toward 0 and below
    % Polar from state 3 (positive branch) sweeps from -theta3 toward 0 and above
    % They cross where pressure and absolute flow angle match.

    d_lo = max(min(d2_neg), min(d3_pos));
    d_hi = min(max(d2_neg), max(d3_pos));

    if d_lo >= d_hi
        error('Polar branches do not overlap in delta — check inputs.');
    end

    N = 20000;
    d_common  = linspace(d_lo, d_hi, N);
    rA_interp = interp1(d2_neg, r2_neg, d_common, 'linear', NaN);
    rB_interp = interp1(d3_pos, r3_pos, d_common, 'linear', NaN);

    diff_r = rA_interp - rB_interp;
    valid  = ~isnan(diff_r);
    sc     = find(diff(sign(diff_r)) ~= 0 & valid(1:end-1) & valid(2:end));

    if isempty(sc)
        error('No intersection found — polars do not cross for these inputs.');
    end

    % Refine all crossings
    d_ints = zeros(size(sc));
    p_ints = zeros(size(sc));
    for ii = 1:length(sc)
        k = sc(ii);
        f1 = diff_r(k); f2 = diff_r(k+1);
        d_ints(ii) = d_common(k) - f1*(d_common(k+1)-d_common(k))/(f2-f1);
        p_ints(ii) = interp1(d_common, rA_interp, d_ints(ii));
    end

    % Physical crossing: above both upstream pressures, take lowest such crossing
    p_base   = max(p2_p1, p3_p1);
    above    = p_ints > p_base * 1.005;
    if any(above)
        [~, best] = min(p_ints(above));
        tmp = find(above); best = tmp(best);
    else
        [~, best] = min(abs(d_ints));   % fallback: closest to centerline
    end
    Phi   = d_ints(best);   % absolute flow direction behind refracted shocks
    p_int = p_ints(best);   % absolute p / p1 at intersection

    fprintf('--- Intersection (regions 4 and 4'') ---\n');
    fprintf('  Flow direction  Phi  = %.4f deg  (from horizontal)\n', Phi);
    fprintf('  p4/p1 = p4''/p1     = %.5f\n', p_int);
    fprintf('  p4    = p4''        = %.2f Pa\n\n', p_int*p1);

    % ── STEP 4: Post-intersection Mach numbers ────────────────────────────────
    % Deflection of shock C relative to state 2 flow:
    delta_C = theta2 - Phi;   % how much C bends the flow from state 2
    delta_D = theta3 + Phi;   % how much D bends the flow from state 3 (Phi negative = upward)
    % (Phi is the absolute angle; state 3 flow was at -theta3)
    delta_D = -theta3 - Phi;  % state 3 at -theta3, final at Phi => delta = Phi-(-theta3)
    delta_D = Phi - (-theta3);

    beta_C = beta_from_M_delta(M2, abs(delta_C), gamma);
    [M4p, ~] = post_shock(M2, beta_C, abs(delta_C), gamma);

    beta_D = beta_from_M_delta(M3, abs(delta_D), gamma);
    [M4,  ~] = post_shock(M3, beta_D, abs(delta_D), gamma);

    fprintf('--- Post-intersection Mach numbers ---\n');
    fprintf('  Shock C deflection (rel to state 2): %.4f deg, beta_C=%.4f deg, M4''=%.4f\n', ...
            abs(delta_C), beta_C, M4p);
    fprintf('  Shock D deflection (rel to state 3): %.4f deg, beta_D=%.4f deg, M4 =%.4f\n\n', ...
            abs(delta_D), beta_D, M4);

    % ── STEP 5: Freestream polar for reference ────────────────────────────────
    [r1p, d1p] = build_polar(M1, gamma, +1);
    [r1n, d1n] = build_polar(M1, gamma, -1);

    % ── STEP 6: Plot ──────────────────────────────────────────────────────────
    figure('Color','w'); hold on; grid on;

    % Freestream polar
    plot(d1p, r1p, 'Color',[0.6 0.6 0.6], 'LineWidth', 1.2, ...
         'DisplayName', sprintf('Freestream polar (M_1=%.2f)', M1));
    plot(d1n, r1n, 'Color',[0.6 0.6 0.6], 'LineWidth', 1.2, ...
         'HandleVisibility','off');

    % Polar from state 2 — inward branch (solid) and outer (dashed)
    plot(d2_pos, r2_pos, 'b--', 'LineWidth', 1.2, ...
         'DisplayName', 'Polar 2+ (state 2, outward)');
    plot(d2_neg, r2_neg, 'b-',  'LineWidth', 2.5, ...
         'DisplayName', sprintf('Polar 2 (state 2, M_2=%.3f)', M2));

    % Polar from state 3 — inward branch (solid) and outer (dashed)
    plot(d3_neg, r3_neg, 'r--', 'LineWidth', 1.2, ...
         'DisplayName', 'Polar 3- (state 3, outward)');
    plot(d3_pos, r3_pos, 'r-',  'LineWidth', 2.5, ...
         'DisplayName', sprintf('Polar 3 (state 3, M_3=%.3f)', M3));

    % State markers
    plot( theta2, p2_p1, 'b.', 'MarkerSize', 22, ...
          'DisplayName', sprintf('State 2  p/p_1=%.3f', p2_p1));
    plot(-theta3, p3_p1, 'r.', 'MarkerSize', 22, ...
          'DisplayName', sprintf('State 3  p/p_1=%.3f', p3_p1));
    plot(0, 1, 'k.', 'MarkerSize', 14, ...
          'DisplayName', 'State 1 (freestream)');

    % Intersection
    plot(Phi, p_int, 'g*', 'MarkerSize', 18, 'LineWidth', 2.5, ...
         'DisplayName', sprintf('Intersection  \\Phi=%.2f°,  p/p_1=%.3f', Phi, p_int));

    % Slip line
    xline(Phi, '--', 'Color', [0.9 0.6 0.1], 'LineWidth', 1.5, ...
          'DisplayName', sprintf('Slip line  \\Phi=%.2f°', Phi));

    xline(0, 'k:', 'LineWidth', 0.8, 'HandleVisibility', 'off');

    xlabel('\delta  [deg]', 'FontSize', 13);
    ylabel('p / p_1  [-]',  'FontSize', 13);
    t = title(sprintf('Nozzle Shock Intersection  (M_1=%.2f, \\theta_2=%.1f°, \\theta_3=%.1f°)', ...
              M1, theta2, theta3), 'FontSize', 14);
    set(t, 'Color', 'k');
    legend('Location', 'north', 'FontSize', 9);
    y_top = p_int * 1.15;
    ylim([0.9, y_top]);

    % ── Summary ───────────────────────────────────────────────────────────────
    fprintf('=== FULL SUMMARY ===\n');
    fprintf('  M1          = %.4f\n',    M1);
    fprintf('  theta2      = %.4f deg\n', theta2);
    fprintf('  theta3      = %.4f deg\n', theta3);
    fprintf('  M2          = %.4f\n',    M2);
    fprintf('  M3          = %.4f\n',    M3);
    fprintf('  p1          = %.2f Pa\n',  p1);
    fprintf('  p2/p1       = %.5f\n',    p2_p1);
    fprintf('  p2          = %.2f Pa\n',  p2_p1*p1);
    fprintf('  p3/p1       = %.5f\n',    p3_p1);
    fprintf('  p3          = %.2f Pa\n',  p3_p1*p1);
    fprintf('  Phi (slip)  = %.4f deg\n', Phi);
    fprintf('  p4/p1       = %.5f\n',    p_int);
    fprintf('  p4 = p4''   = %.2f Pa\n',  p_int*p1);
    fprintf('  M4  (upper) = %.4f\n',    M4);
    fprintf('  M4'' (lower) = %.4f\n',   M4p);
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
    b_lo = mu + 0.01;  b_hi = betas(idx_max);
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
    Mn1    = M1 * sind(beta);
    Mn2_sq = (1 + (gamma-1)/2*Mn1^2) / (gamma*Mn1^2 - (gamma-1)/2);
    M2     = sqrt(Mn2_sq) / sind(beta - delta);
    p2_p1  = 1 + 2*gamma/(gamma+1)*(Mn1^2 - 1);
end
