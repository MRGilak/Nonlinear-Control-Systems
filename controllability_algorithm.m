% Symbolic controllability algorithm for nonlinear systems
% Usage:
% [is_controllable, controllability_rank, controllability_matrix] = controllability_algorithm(f, g_list, x, x0, max_order)
% f: symbolic drift vector field (n x 1)
% g_list: cell array of symbolic control vector fields {g1, g2, ..., gm} (each n x 1)
% x: symbolic state vector (n x 1)
% x0: point to evaluate controllability (n x 1 numeric)
% max_order: maximum order of Lie brackets to compute (integer)

function [is_controllable, controllability_rank, Delta, Delta_rank, phi, new_coords] = controllability_algorithm(f, g_list, x, x0)
    % Implements Isidori's algorithm for input-affine nonlinear systems
    % Returns:
    %   is_controllable: true/false
    %   controllability_rank: rank of final distribution at x0
    %   Delta: cell array of basis vectors for minimal distribution
    %   Delta_rank: dimension of minimal distribution
    %   phi: symbolic diffeomorphism (if not fully controllable)
    %   new_coords: system in new coordinates (if not fully controllable)

    n = length(x);
    m = length(g_list);
    % Step 1: Initial distribution G
    Delta_prev = g_list;
    Delta = Delta_prev;
    done = false;
    step = 0;
    while ~done
        step = step + 1;
        fprintf('\nStep %d:\n', step);
        disp('Current distribution (Delta) basis vectors:');
        for i = 1:length(Delta)
            disp(Delta{i});
        end
        % Compute all Lie brackets [f, v] for v in Delta_prev
        new_dirs = {};
        disp('Lie brackets [f, Delta]:');
        for i = 1:length(Delta_prev)
            lb = lie_bracket(f, Delta_prev{i}, x);
            disp(lb);
            if ~is_duplicate(lb, Delta, new_dirs)
                new_dirs{end+1} = lb;
            end
        end
        % Check involutivity: all Lie brackets of pairs in Delta
        involutive = true;
        disp('Checking involutivity:');
        for i = 1:length(Delta)
            for j = i:length(Delta)
                lb_ij = lie_bracket(Delta{i}, Delta{j}, x);
                % Check if lb_ij is in the span of Delta
                mat_D = sym(zeros(n, length(Delta)));
                for kk = 1:length(Delta)
                    mat_D(:,kk) = Delta{kk};
                end
                coeffs = linsolve(mat_D, lb_ij);
                if any(isnan(coeffs)) || any(isinf(coeffs))
                    involutive = false;
                end
                fprintf('Lie bracket [%d,%d]:\n', i, j);
                disp(lb_ij);
            end
        end
        if involutive
            disp('Delta is involutive.');
        else
            disp('Delta is NOT involutive.');
        end
        % Step 3: Update distribution
        Delta_new = [Delta, new_dirs];
        % Step 4: Check if span grows
        mat = sym(zeros(n, length(Delta_new)));
        for k = 1:length(Delta_new)
            mat(:,k) = Delta_new{k};
        end

        % evaluate rank at x0 (use num2cell for substitution)
        rnk = rank(subs(mat, x, num2cell(x0)));

        % Build symbolic matrix from previous Delta for comparison
        mat_old = sym(zeros(n, length(Delta)));
        for kk = 1:length(Delta)
            mat_old(:,kk) = Delta{kk};
        end

        if length(Delta_new) == length(Delta) || rnk == rank(subs(mat_old, x, num2cell(x0)))
            done = true;
        else
            Delta_prev = Delta_new;
            Delta = Delta_new;
        end
    end
    Delta_rank = rnk;
    controllability_rank = Delta_rank;
    is_controllable = (Delta_rank == n);

    % Step 5: If not fully controllable, find lambda and phi
    % Always construct new coordinates and transformed system
    % Build symbolic matrix from Delta for null space calculation
    mat_final = sym(zeros(n, length(Delta)));
    for kk = 1:length(Delta)
        mat_final(:,kk) = Delta{kk};
    end
    mat = subs(mat_final, x, num2cell(x0));
    null_basis = null(mat.'); % Each row is a lambda
        % Formulate and display correct PDEs for lambda
        disp('PDEs for lambda (grad(lambda) . Delta_k = 0 for each basis vector Delta_k):');
        num_lambdas = n - Delta_rank;
        lambda_syms = sym('lambda', [num_lambdas, 1]);
        grad_lambda = sym('grad_lambda', [n, num_lambdas]);
        for l = 1:num_lambdas
            for k = 1:Delta_rank
                fprintf('grad(lambda_%d) . Delta_%d = 0\n', l, k);
                disp(dot(grad_lambda(:,l), Delta{k}));
            end
        end
        % For illustration, use x(1:Delta_rank) as first coordinates, null_basis.' * x as remaining
        % Find n-Delta_rank independent lambda functions.
        % Strategy: try to find constant linear lambdas lambda = b' * x by numeric sampling
        num_lambdas = n - Delta_rank;
        lambda_sol = cell(num_lambdas,1);
        % Build symbolic mat_final (n x Delta_rank)
        mat_final = sym(zeros(n, length(Delta)));
        for kk = 1:length(Delta)
            mat_final(:,kk) = Delta{kk};
        end
        % Numeric sampling to find constant b with b' * Delta_k(x) == 0 for all x
        samples = 6;
        bigA = [];
        rng(0);
        for s = 1:samples
            xr = num2cell(randn(n,1));
            Ar = double(subs(mat_final, x, xr)); % n x Delta_rank
            % Stack rows of Ar' to form constraints Ar' * b = 0 => (Delta_rank x n) * b =0
            bigA = [bigA; Ar.']; %#ok<AGROW>
        end
        % Find numeric nullspace for b
        Bnull = null(bigA); % n x r
        % Verify candidate b vectors symbolically and collect independent ones
        found = 0;
        verified_bs = [];
        candidates = {};
        for c = 1:size(Bnull,2)
            bnum = Bnull(:,c);
            % form linear lambda candidate robustly regardless of row/col shapes
            lambda_cand = sum(sym(bnum) .* x); % b' * x
            if satisfiesPDE(lambda_cand, Delta, x)
                candidates{end+1} = lambda_cand; %#ok<AGROW>
            end
        end
        % Fallback: try unused simple variables that satisfy PDEs
        present_vars = false(1, n);
        for k = 1:Delta_rank
            for v = 1:n
                if has(Delta{k}, x(v))
                    present_vars(v) = true;
                end
            end
        end
        unused_vars = find(~present_vars);
        for idx = 1:length(unused_vars)
            lam = x(unused_vars(idx));
            if satisfiesPDE(lam, Delta, x)
                candidates{end+1} = lam; %#ok<AGROW>
            end
        end
        % Additional fallback: simple linear combos of unused vars
        if length(candidates) < num_lambdas
            for i1 = 1:length(unused_vars)
                for i2 = i1+1:length(unused_vars)
                    lam = x(unused_vars(i1)) + x(unused_vars(i2));
                    if satisfiesPDE(lam, Delta, x)
                        candidates{end+1} = lam; %#ok<AGROW>
                    end
                    if length(candidates) >= num_lambdas, break; end
                end
                if length(candidates) >= num_lambdas, break; end
            end
        end
        % Select up to num_lambdas independent candidates
        sel = 0; seen = {};
        for c = 1:length(candidates)
            lam = candidates{c};
            % check independence against already selected
            independent = true;
            for s = 1:length(seen)
                if isequal(simplify(jacobian([seen{s}; lam], x)), simplify(jacobian(seen{s}, x)))
                    independent = false; break;
                end
            end
            if independent
                sel = sel + 1;
                lambda_sol{sel} = lam;
                seen{end+1} = lam; %#ok<AGROW>
                if sel == num_lambdas, break; end
            end
        end
        % Fill remaining with symbolic placeholders if needed
        for l = 1:num_lambdas
            if isempty(lambda_sol{l})
                lambda_sol{l} = sym(['lambda_' num2str(l)]);
            end
        end
        % Concatenate lambda solutions into lambda_vec and ensure uniqueness
        lambda_vec = [];
        % enforce unique lambda solutions
        uniq = {};
        for l = 1:num_lambdas
            cand = lambda_sol{l};
            isdup = false;
            for q = 1:length(uniq)
                if isequal(simplify(cand - uniq{q}), sym(0))
                    isdup = true; break;
                end
            end
            if ~isdup
                uniq{end+1} = cand; %#ok<AGROW>
                lambda_vec = [lambda_vec; cand];
            end
        end
        % if duplicates removed and not enough lambdas, try to add distinct unused vars
        if length(uniq) < num_lambdas
            present_vars = false(1,n);
            for k = 1:Delta_rank
                for v = 1:n
                    if has(Delta{k}, x(v))
                        present_vars(v) = true;
                    end
                end
            end
            unused_vars = find(~present_vars);
            for u = 1:length(unused_vars)
                if length(uniq) >= num_lambdas, break; end
                cand = x(unused_vars(u));
                % ensure not already present
                isdup = false;
                for q = 1:length(uniq)
                    if isequal(simplify(cand - uniq{q}), sym(0))
                        isdup = true; break;
                    end
                end
                if ~isdup && satisfiesPDE(cand, Delta, x)
                    uniq{end+1} = cand; %#ok<AGROW>
                    lambda_vec = [lambda_vec; cand];
                end
            end
        end
        % final safety: for any missing lambdas try polynomial ansatz (degree 2)
        for l = length(uniq)+1:num_lambdas
            assigned = false;
            % build monomial basis up to degree 2
            mons = [];
            for i = 1:n
                mons = [mons; x(i)];
            end
            for i = 1:n
                mons = [mons; x(i)^2];
                for j = i+1:n
                    mons = [mons; x(i)*x(j)];
                end
            end
            m = length(mons);
            coeffs = sym('c', [m,1]);
            lam_expr = mons.' * coeffs; % polynomial ansatz
            % build linear equations A*c = 0 from PDEs grad(lam) . Delta_k = 0
            eqs = [];
            grad_lam = gradient(lam_expr, x);
            for k = 1:Delta_rank
                eqs = [eqs; expand(dot(grad_lam, Delta{k}))];
            end
            % eqs are symbolic expressions linear in coeffs; build linear system
            % We'll use the jacobian of eqs w.r.t. coeffs to form the coefficient matrix
            % Use jacobian trick to build linear system
            M = jacobian(eqs, coeffs);
            % Find nullspace of M by evaluating at x0 (numeric) and using numeric null
            nz = [];
            try
                Mnum = double(subs(M, x, num2cell(x0)));
                if all(isfinite(Mnum(:)))
                    nz = null(Mnum);
                end
            catch
                nz = [];
            end
            if ~isempty(nz)
                % take first null vector
                cnum = nz(:,1);
                lam_found = simplify(mons.' * sym(cnum));
                if satisfiesPDE(lam_found, Delta, x)
                    lambda_vec = [lambda_vec; lam_found];
                    assigned = true;
                end
            end
            if ~assigned
                lambda_vec = [lambda_vec; sym(['lambda_' num2str(l)])];
            end
        end

        % Now select phi_first (Delta_rank entries) from state variables not equal to lambdas
        lambda_vars = false(1,n);
        for v = 1:n
            for l = 1:num_lambdas
                if isequal(simplify(lambda_vec(l) - x(v)), sym(0))
                    lambda_vars(v) = true; break;
                end
            end
        end
        candidates_vars = find(~lambda_vars);
        found_phi = false;
        % try combinations and permutations of candidates_vars
        combos = nchoosek(1:length(candidates_vars), min(Delta_rank,length(candidates_vars)));
        for ci = 1:size(combos,1)
            selidx = candidates_vars(combos(ci,:));
            perms_sel = perms(selidx);
            for pi = 1:size(perms_sel,1)
                phi_first_try = x(perms_sel(pi,:));
                phi_try = [phi_first_try; lambda_vec];
                J_try = jacobian(phi_try, x);
                det_num = double(subs(det(J_try), x, num2cell(x0)));
                if ~isnan(det_num) && abs(det_num) > 1e-6
                    phi = phi_try;
                    found_phi = true; break;
                end
            end
            if found_phi, break; end
        end
        if ~found_phi
            % fallback: use first Delta_rank state vars (distinct) not equal lambdas
            phi_first = x(setdiff(1:n, find(lambda_vars), 'stable'));
            if length(phi_first) < Delta_rank
                phi_first = x(1:Delta_rank);
            else
                phi_first = phi_first(1:Delta_rank);
            end
            phi = [phi_first; lambda_vec];
            warning('Could not find phi with nonzero numeric Jacobian at x0; returning best-effort phi (may not be diffeomorphism).');
        else
            disp('Found phi with nonzero numeric Jacobian at x0.');
        end

        % Post-process: ensure phi entries are unique. If duplicates exist,
        % try to replace them with unused state variables. If no unused
        % variables remain, leave placeholders and warn the user.
        try
            phi_syms = phi;
            unique_list = phi_syms(1);
            for ii = 2:length(phi_syms)
                isdup = false;
                for jj = 1:length(unique_list)
                    if isequal(simplify(phi_syms(ii) - unique_list(jj)), sym(0))
                        isdup = true; break;
                    end
                end
                if isdup
                    replacement = [];
                    for v = 1:n
                        used = false;
                        for kk = 1:length(unique_list)
                            if isequal(simplify(x(v) - unique_list(kk)), sym(0))
                                used = true; break;
                            end
                        end
                        if ~used
                            replacement = x(v); break;
                        end
                    end
                    if isempty(replacement)
                        warning('Duplicate entries detected in phi; could not find unused state to replace position %d.', ii);
                    else
                        phi_syms(ii) = replacement;
                        unique_list(end+1) = replacement;
                    end
                else
                    unique_list(end+1) = phi_syms(ii);
                end
            end
            phi = phi_syms;
        catch
            % If anything goes wrong here, continue and show phi as-is
        end

        disp('Coordinate transformation phi(x):');
        disp(phi);
    % Compute Jacobian of phi
    J_phi = jacobian(phi, x);
    % Transform system
    bar_f = simplify(J_phi * f);
    bar_g_list = {};
    for i = 1:length(g_list)
        bar_g_list{i} = simplify(J_phi * g_list{i});
    end
        disp('Transformed system in z-coordinates:');
        disp('z_dot = f_bar(z) + g_bar(z)u');
        disp('f_bar(z):');
        disp(bar_f);
        for i = 1:length(bar_g_list)
            fprintf('g_bar_%d(z):\n', i);
            disp(bar_g_list{i});
        end
    new_coords.phi = phi;
    new_coords.J_phi = J_phi;
    new_coords.bar_f = bar_f;
    new_coords.bar_g_list = bar_g_list;
end

function lb = lie_bracket(f, g, x)
    % Compute Lie bracket [f, g](x) = Dg(x)*f(x) - Df(x)*g(x)
    Df = jacobian(f, x);
    Dg = jacobian(g, x);
    lb = simplify(Dg*f - Df*g);
end

function flag = is_duplicate(vec, existing, new_list)
    % Check if vec is already in existing or new_list (up to symbolic equality)
    flag = false;
    for i = 1:length(existing)
        if isequal(simplify(vec - existing{i}), zeros(size(vec)))
            flag = true;
            return;
        end
    end
    for i = 1:length(new_list)
        if isequal(simplify(vec - new_list{i}), zeros(size(vec)))
            flag = true;
            return;
        end
    end
end

function ok = satisfiesPDE(lambda_fun, Delta, x)
    % Check whether grad(lambda_fun) . Delta{k} == 0 for all k
    ok = true;
    try
        grad_lambda = gradient(lambda_fun, x);
        for k = 1:length(Delta)
            expr = simplify(dot(grad_lambda, Delta{k}));
            if ~isequal(expr, sym(0))
                % try numeric test at random points
                pts = randn(length(x),3);
                numeric_ok = true;
                for s = 1:size(pts,2)
                    val = double(subs(expr, x, num2cell(pts(:,s))));
                    if abs(val) > 1e-8
                        numeric_ok = false; break;
                    end
                end
                if ~numeric_ok
                    ok = false; return;
                end
            end
        end
    catch
        ok = false;
    end
end
