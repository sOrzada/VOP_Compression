function [G, y, out] = lmax_diff_cp_prune(Sv, A, tol, maxit, pool, compress, maxrows)
    % min_{y in simplex} lambda_max( Sv - sum_w y_w*A{w} ), cutting planes.
    % Optimized variant of lmax_diff_cp for large m (numel(A) > ~1000):
    %   - {A_w} flattened into one dense matrix B (m x Nc^2) so that forming
    %     Ay and the cut rows are single BLAS calls instead of pagemtimes/broadcasts.
    %   - inactive LP rows are pruned so the LP stays small (safe: the LP
    %     remains a valid relaxation; dropped cuts are regenerated if needed).
    % pool (optional): pass a previous out (same A, any Sv) to warm-start cuts.
    % maxrows (optional): LP row count above which inactive cuts are dropped.
    if nargin<3 || isempty(tol),   tol=1e-9;  end
    if nargin<4 || isempty(maxit), maxit=300; end
    if nargin<7 || isempty(maxrows), maxrows=400; end
    m  = numel(A);  Nc = size(Sv,1);  Sv = (Sv+Sv')/2;

    % Flatten A into one dense matrix B (m x Nc^2), row w = A{w}(:)'.
    if nargin>=5 && ~isempty(pool) && isfield(pool,'B')
        B = pool.B;                                % same A -> reuse
    else
        A3 = cat(3, A{:});
        A3 = (A3 + permute(conj(A3),[2 1 3]))/2;  % Hermitian part, as before
        B  = reshape(A3, [], m).';                 % .' = no conjugation
    end

    ncut = 4;                                   % cuts added per iterate (free: full eig available)
    descision = 5;
    if nargin<5 || isempty(pool)
        y = ones(m,1)/m;  
        [Q, c, X] = cuts(y, Sv, B, ncut);
    else
        Q = pool.Q;                             % x'A{w}x rows do NOT depend on Sv
        c = cellfun(@(x) real(x'*Sv*x), pool.X);  % only c does -> recompute
        y = ones(m,1)/m;
    end
    f = [zeros(m,1); 1];  
    Aeq = [ones(1,m), 0];  
    beq = 1;
    lb = [zeros(m,1); -inf];
    opt = optimoptions('linprog','Display','off','Algorithm','dual-simplex-highs');
    LP = -inf;  G = inf;
    for k = 1:maxit
        z = linprog(f, [-Q, -ones(size(Q,1),1)], -c, Aeq, beq, lb, [], opt);
        if isempty(z)
            break; 
        end
        y = z(1:m);  LP = z(end);
        if compress && LP >0
            descision=10;
            break;
        end
        [Qn, cn, Xn, G] = cuts(y, Sv, B, ncut); % oracle: 1 eigendecomposition
        if compress && G<=0
            descision=-1;
            break
        end
        Q = [Q; Qn];  
        c = [c; cn];  
        X = [X; Xn];
        % drop inactive cuts so the LP stays small
        if size(Q,1) > maxrows
            act = (Q*y + LP - c) <= 1e-6*max(1,abs(LP));  % ~zero slack = active
            act(end-numel(cn)+1:end) = true;              % always keep the fresh cuts
            Q = Q(act,:);  c = c(act);  X = X(act);
        end
        if G - LP <= tol*max(1,abs(G))
            break; 
        end
    end
    if compress
        G=descision;
    end
    out.LP = LP;  out.gap = G - LP;  out.y = y;  out.Q = Q;  out.X = X;
    out.B = B;                                  % lets the next call reuse B
    %disp(out.gap)
    %disp(k)
end
    
    function [Q, c, X, G] = cuts(y, Sv, B, ncut)
    [~, Nc2] = size(B);
    Nc = round(sqrt(Nc2));
    Ay = reshape(y.' * B, Nc, Nc);              % fine: y is real
    M = Sv - Ay;  M = (M+M')/2;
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
        V(:,j) = conj(xx(:));                   % FIX: conjugate here
        c(j)  = real(X{j}'*Sv*X{j});
    end
    Q = real(B * V).';                          % now equals x' A_w x
    end