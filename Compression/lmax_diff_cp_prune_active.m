function [decision, y, out] = lmax_diff_cp_prune_active(Sv, A3, tol, maxit, maxrows, tol_vop, init_size, max_outer)
% Active-set (working-set) variant of lmax_diff_cp_prune for large m.
%   Sv    : Nc x Nc matrix under test
%   A3    : Nc x Nc x m array of VOPs (same layout as V_sub in run_rco_fw_iter)
%   decision: -1 = dominated (lambda_max <= 0), 10 = not dominated, 5 = undecided
%   y     : full weight vector (m x 1), zero outside the final working set
%
% The inner CP solver only sees the current subset S, so the LP has |S|+1
% variables instead of m+1.  Early exits:
%   * inner G <= 0  -> dominated (return -1 immediately)
%   * outer G_lb > 0 -> not dominated (return 10 immediately)
if nargin<3 || isempty(tol),      tol=1e-6;   end
if nargin<4 || isempty(maxit),    maxit=300;  end
if nargin<5 || isempty(maxrows),  maxrows=400;end
if nargin<6 || isempty(tol_vop),  tol_vop=1e-4;end
if nargin<7 || isempty(init_size),init_size=20;end
if nargin<8 || isempty(max_outer),max_outer=100;end

max_candidates = 10; %Maximum number of candidate VOPs added to subset in each iteration.
Sv_init_candidates = 10; %Maximum number of candidates add in first step, using top eigenvector of Sv.
Nc = size(Sv,1);
m  = size(A3,3);
Sv = (Sv+Sv')/2;
A3 = (A3 + permute(conj(A3),[2 1 3]))/2;   % Hermitian part, as in original

% Start with the dominant VOPs, then add the 10 best VOPs for the top eigenvector of Sv
S = (1:min(init_size, m)).';
if m > numel(S)
    [U,E] = eig(Sv);
    [~,i] = max(real(diag(E)));
    x = U(:,i);
    q = real(pagemtimes(pagemtimes(x', A3), x));
    q = q(:);
    q(S) = -inf;                                  % never select the initial VOPs twice
    [~,ord] = sort(q, 'descend');
    S = unique([S; ord(1:min(Sv_init_candidates, m-numel(S)))]);

end
S = S(:);

% Initialize warm-start variables (empty on first outer iteration)
y_prev = [];
Q_prev = [];
c_prev = [];

for outer = 1:max_outer
    % ---- 1. Build B_sub for current S ----
    B_sub = reshape(A3(:,:,S), [], numel(S)).';

    % ---- 2. Prepare warm-start for inner CP ----
    if outer == 1
        y0 = [];  Q0 = [];  c0 = [];  X0 = [];
    else
        y0 = zeros(numel(S),1);
        y0(1:numel(y_prev)) = y_prev;
        if ~isempty(Q_prev) && isfield(out_core,'X') && ~isempty(out_core.X)
            X_old = out_core.X;
            n_cuts = numel(X_old);
            Q0 = zeros(n_cuts, numel(S));
            for j = 1:n_cuts
                xj = X_old{j};
                q_row = real(pagemtimes(pagemtimes(xj', A3(:,:,S)), xj));
                Q0(j,:) = q_row(:).';
            end
            c0 = c_prev;
            X0 = X_old;                 % <-- pass eigenvectors to inner solver
        else
            Q0 = []; c0 = []; X0 = [];
        end
    end

    % ---- 3. Call inner CP with warm-start ----
    [inner_dec, y_sub, out_core] = lmax_cp_core(Sv, B_sub, tol, maxit, maxrows, y0, Q0, c0, X0);

    % Save for next outer iteration
    y_prev = y_sub;
    Q_prev = out_core.Q;   % store final cuts (will be extended next time)
    c_prev = out_core.c;

    % Full-length y (zeros outside S)
    y = zeros(m,1);
    y(S) = y_sub;

    % ---- 4. Dominated by subset? (G <= 0 on subset => full optimum <= 0) ----
    if inner_dec == -1
        decision = -1;
        out = out_core;  out.S = S;  out.outer = outer;
        return;
    end

    % ---- 5. Top eigenvector of the residual M = Sv - sum_{w in S} y_w A_w ----
    Ay = reshape(y_sub.' * B_sub, Nc, Nc);
M  = Sv - Ay;  M = (M+M')/2;
    [U,E] = eig(M);
    [~,idx] = max(real(diag(E)));
    x = U(:,idx);

    % ---- 6. Evaluate q_w = x'A_w x for ALL VOPs (one pagemtimes call) ----
    q_all = real(pagemtimes(pagemtimes(x', A3), x));
    q_all = q_all(:);                         % m x 1

    avg_S = y_sub' * q_all(S);                % = x'Sv x - G_subset
    q_max = max(q_all);

    % Lower bound on the FULL problem:  G_lb = x'Sv x - max_w q_w
    G_lb = out_core.G + avg_S - q_max;        % = x'Sv x - q_max
    % ---- 7. Certified not dominated? ----
    if G_lb > 0
        decision = 10;
        out = out_core;  out.S = S;  out.outer = outer;  out.G_lb = G_lb;
        return;
end

    % ---- 8. Select VOPs to add: q_w significantly above current average ----
    threshold = avg_S + tol_vop*max(1,abs(out_core.G));
    candidates = find(q_all > threshold);
    candidates = setdiff(candidates, S);

    if isempty(candidates)
        % No beneficial VOPs left; cannot certify either way
        decision = 5;
        out = out_core;  out.S = S;  out.outer = outer;  out.G_lb = G_lb;
        return;
end

    % Add the best candidates (cap to keep the LP small)
    [~, order] = sort(q_all(candidates), 'descend');
    n_add = min(numel(candidates), max_candidates);
    S = [S; candidates(order(1:n_add))];   % <-- vertical concatenation
end

decision = 5;   % max_outer reached
out = out_core;  out.S = S;  out.outer = max_outer; out.X = [];
end

% =========================================================================
function [decision, y, out] = lmax_cp_core(Sv, B, tol, maxit, maxrows, y0, Q0, c0, X0)
% Core cutting-plane solver on subset B (|S| x Nc^2).
% Returns decision = -1 if G <= 0 (dominated), otherwise 0.
% Always computes G at the final y before any early exit.
m = size(B,1);
Nc = size(Sv,1);
ncut = 4;

% Warm-start y
if nargin >= 6 && ~isempty(y0)
    y = y0(:);
    y = y / sum(y);
else
    y = ones(m,1)/m;
end

% Warm-start cuts
if nargin >= 7 && ~isempty(Q0) && ~isempty(c0)
    Q = Q0;  c = c0;
    if nargin >= 9 && ~isempty(X0)
        X = X0;                 % <-- use provided eigenvectors (never empty)
    else
        X = cell(numel(c0), 1); % fallback, should not happen
    end
else
    [Q, c, X] = cuts(y, Sv, B, ncut);
end

f   = [zeros(m,1); 1];
Aeq = [ones(1,m), 0];
beq = 1;
lb  = [zeros(m,1); -inf];
opt = optimoptions('linprog','Display','off','Algorithm','dual-simplex-highs');
LP = -inf;  G = inf;
decision = 0;

for k = 1:maxit
    z = linprog(f, [-Q, -ones(size(Q,1),1)], -c, Aeq, beq, lb, [], opt);
    if isempty(z), break; end
    y = z(1:m);  LP = z(end);

    [Qn, cn, Xn, G] = cuts(y, Sv, B, ncut);

    if G <= 0
        decision = -1;
        break;
    end
    if LP > 0
        break;
    end

    Q = [Q; Qn];
    c = [c; cn];
    X = [X; Xn];                % <-- append new eigenvectors

    if size(Q,1) > maxrows
        act = (Q*y + LP - c) <= 1e-6*max(1,abs(LP));
        act(end-numel(cn)+1:end) = true;
        Q = Q(act,:);  c = c(act);
        X = X(act);             % <-- prune X together with Q and c
    end

    if G - LP <= tol*max(1,abs(G))
        break;
    end
end
out.LP = LP;  out.gap = G - LP;  out.y = y;  out.G = G;
out.Q = Q;  out.c = c;  out.X = X;
end
% =========================================================================
function [Q, c, X, G] = cuts(y, Sv, B, ncut)
[~, Nc2] = size(B);
Nc = round(sqrt(Nc2));
Ay = reshape(y.' * B, Nc, Nc);
M  = Sv - Ay;  M = (M+M')/2;
[U,E] = eig(M);  e = real(diag(E));
[~, idx] = sort(e,'descend');
idx = idx(1:min(ncut,numel(idx)));
G = e(idx(1));
n = numel(idx);
X = cell(n,1);  c = zeros(n,1);
V = zeros(Nc2, n, 'like', M);
for j = 1:n
    X{j} = U(:,idx(j));
    xx = X{j} * X{j}';
    V(:,j) = conj(xx(:));
    c(j)  = real(X{j}'*Sv*X{j});
end
Q = real(B * V).';
end

