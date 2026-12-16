function [R,y] = run_lmax_diff_cp(matrices, V_sub, compress)
    % This function is used to handle data between rco_fw_gt and the main
    % compression algorithm function.
    
    Nvop = size(V_sub,3);
    Nmat=size(matrices,3);
    Qvop_cell = cell(Nvop,1); %rco_fw_gt takes VOPs as cell array.
    prune_switch = 1;
    for a = 1:Nvop
        Qvop_cell{a}=(V_sub(:,:,a));
    end
    
    
    y=ones(Nvop,Nmat);
    R=zeros(Nmat,1); %Initialize R
    if Nmat > 1 % We only apply lots of matrices when we don't care about y
        parfor a=1:Nmat %This parfor loop can be run in threaded environment
            %[R(a), ~, ~, ~] = rco_fw_gt(matrices(:,:,a), Qvop_cell, true, 5e-4, 500);
            if compress
                if Nvop >= prune_switch
                    [R(a), y(:,a),~] = lmax_diff_cp_prune(matrices(:,:,a), Qvop_cell, 1e-4, 250, [], true);
                else
                    [R(a), y(:,a),~] = lmax_diff_cp(matrices(:,:,a), Qvop_cell, 1e-4, 250, [], true);
                end
            else
                if Nvop >= prune_switch
                    [R(a), y(:,a),~] = lmax_diff_cp_prune(matrices(:,:,a), Qvop_cell, 1e-4, 250, [], false);
                else
                    [R(a), y(:,a),~] = lmax_diff_cp(matrices(:,:,a), Qvop_cell, 1e-4, 250, [], false);
                end
            end
        end
    else %If we care about y, we just provide a single matrix.
        if compress
            if Nvop >= prune_switch
                [R, y,~] = lmax_diff_cp_prune(matrices, Qvop_cell, 5e-4, 500, [], true);
            else
                [R, y,~] = lmax_diff_cp(matrices, Qvop_cell, 5e-4, 500, [], true);
            end
        else
            if Nvop >= prune_switch
                [R, y,~] = lmax_diff_cp_prune(matrices, Qvop_cell, 1e-4, 300, [], false);
            else
                [R, y,~] = lmax_diff_cp(matrices, Qvop_cell, 1e-4, 300, [], false);
            end
            %[R, y, ~] = lmax_diff_cp_prune(matrices, Qvop_cell, 1e-4, 300, [], false);
        end
    end
    
    % The following lines could improve the overestimation by distributing the wheigths to fewer VOPs. Very experimental...
    %if not(compress) && Nmat == 1
    % y0_fw = coefficients from the full FW run
    %    c = y;  best = inf;
    %    for k = 2:min(12,m)
    %        [~,ord] = sort(c,'descend');  supp = ord(1:k);
    %        [Gk, yk, ~] = lmax_diff_fw(matrices, Q{supp}, tol, 300);   % re-solve on the face
    %        inj = Gk / norm(yk)^2;                               % = total injected into M_w
    %        if inj < best, best = inj; c = zeros(1,m); c(supp) = yk; end
    %    end
    %    y=c;
    %end
    
return
end