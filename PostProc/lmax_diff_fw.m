function [G, y, out] = lmax_diff_fw(Sv, A, tol, maxit, y0, compress)
    % min_{y in simplex} G(y) = lambda_max( Sv - sum_w y_w*A{w} )
    % Certified at every iterate:  G(y) - G* <= out.gap
    % By Stephan Orzada @ DKFZ developed with GLM 5.3

    if nargin<3 || isempty(tol),   tol=1e-12;  end
    if nargin<4 || isempty(maxit), maxit=5000; end
    if nargin<5, y0=[]; end
    
    options = optimset('TolX',1e-6,'Display','off');
    m = numel(A);  Nc = size(Sv,1);
    Sv = (Sv+Sv')/2;
    A3 = zeros(Nc,Nc,m);
    for w = 1:m, A3(:,:,w) = (A{w}+A{w}')/2; end
    A2 = reshape(A3, Nc*Nc, m);

    if isempty(y0)
        y = ones(m,1)/m;
    else
        y = y0(:)/sum(y0);
    end
    descision = 10;
    gap = inf;
    for k = 1:maxit
        Ay = reshape(A2*y, Nc, Nc);
        M  = Sv - Ay;
        M = (M+M')/2;
        [U,E] = eig(M);
        [G,i] = max(real(diag(E)));
        x  = U(:,i);                         % unit-norm top eigenvector
        % q  = zeros(m,1);
        % for w = 1:m
        %     q(w) = real(x'*A3(:,:,w)*x);
        % end
        q = squeeze(real(pagemtimes(pagemtimes(x',A3),x)));
        
        gap = max(q) - y'*q;                 % FW gap (valid even at crossings)
        if gap <= tol*max(1,abs(G))
            break
        end
        if compress
            if G<=0
                descision = -1;
                break
            elseif G-gap > 0
                descision = 10;
                break
            end
        end
        [~,ws] = max(q);
        dA = A3(:,:,ws) - Ay;
        a  = fminbnd(@(al) max(real(eig(M - al*dA))), 0, 1, ...
                     options);
        y  = (1-a)*y;
        y(ws) = y(ws) + a;
    end
    Ay = reshape(A2*y, Nc, Nc);
    out.G = max(real(eig(((Sv-Ay)+(Sv-Ay)')/2)));
    out.gap = gap;  out.y = y;
    if compress
        G=descision;
    end
    
end