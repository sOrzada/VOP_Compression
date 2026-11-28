function [G, y, out] = lmax_diff_cp(Sv, A, tol, maxit, pool, compress)
    % min_{y in simplex} lambda_max( Sv - sum_w y_w*A{w} ), cutting planes.
    % pool (optional): pass a previous out (same A, any Sv) to warm-start cuts.
    % This code uses Kelley's cutting‑plane method to determine upper boundedness
    % Developed by Stephan Orzada at DKFZ, with the help of GLM 5.3
    if nargin<3 || isempty(tol),   tol=1e-9;  end
    if nargin<4 || isempty(maxit), maxit=300; end
    m  = numel(A);  Nc = size(Sv,1);  Sv = (Sv+Sv')/2;
    A3 = zeros(Nc,Nc,m);
    delta = 1e-9*max(1,norm(Sv));
    for w = 1:m, A3(:,:,w) = (A{w}+A{w}')/2; end
    ncut = 4;                                   % cuts added per iterate (free: full eig available)
    descision = 5;
    if nargin<5 || isempty(pool)
        y = ones(m,1)/m;  
        [Q, c, X] = cuts(y, Sv, A3, ncut);
    else
        Q = pool.Q;                             % x'A{w}x rows do NOT depend on Sv
        c = cellfun(@(x) real(x'*Sv*x), pool.X);  % only c does -> recompute
        y = ones(m,1)/m;
    end
    f = [zeros(m,1); 1];  
    Aeq = [ones(1,m), 0];  
    beq = 1;
    lb = [zeros(m,1); -inf];
    opt = optimoptions('linprog','Display','off');
    LP = -inf;  G = inf;
    for k = 1:maxit
        z = linprog(f, [-Q, -ones(size(Q,1),1)], -c, Aeq, beq, lb, [], opt);
        if isempty(z)
            break; 
        end
        y = max(z(1:m),0);
        y=y/sum(y);  
        LP = z(end);
        if compress && LP >0
            descision=10;
            break;
        end
        [Qn, cn, Xn, G] = cuts(y, Sv, A3, ncut); % oracle: 1 eigendecomposition
        if compress && G <=-delta
            descision=-1;
            break
        end
        Q = [Q; Qn];  
        c = [c; cn];  
        X = [X; Xn];
        if G - LP <= tol*max(1,abs(G))
            break; 
        end
    end
    if compress
        G=descision;
    end
    out.LP = LP;  out.gap = G - LP;  out.y = y;  out.Q = Q;  out.X = X;
    %disp(out.gap)
    end
    
    function [Q, c, X, G] = cuts(y, Sv, A3, ncut)
    m = size(A3,3);  
    Nc = size(Sv,1);
    Ay = zeros(Nc);
    for w = 1:m
        Ay = Ay + y(w)*A3(:,:,w); 
    end
    M = Sv - Ay;  M = (M+M')/2;
    [U,E] = eig(M);  
    e = real(diag(E));
    [~, idx] = sort(e,'descend');  
    idx = idx(1:min(ncut,numel(idx)));
    G = e(idx(1));
    Q = zeros(numel(idx),m);  
    c = zeros(numel(idx),1);  
    X = cell(numel(idx),1);
    for j = 1:numel(idx)
        x = U(:,idx(j));  
        X{j} = x;
        for w = 1:m
            Q(j,w) = real(x'*A3(:,:,w)*x); 
        end
        c(j) = real(x'*Sv*x);
    end
    end