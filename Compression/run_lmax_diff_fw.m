function [R,y] = run_lmax_diff_fw(matrices, V_sub, compress)
    % This function is used to handle data between rco_fw_gt and the main
    % compression algorithm function.
    
    Nvop = size(V_sub,3);
    Nmat=size(matrices,3);
    Qvop_cell = cell(Nvop,1); %rco_fw_gt takes VOPs as cell array.
    for a = 1:Nvop
        Qvop_cell{a}=(V_sub(:,:,a));
    end
    y=ones(Nvop,1);
    R=zeros(Nmat,1); %Initialize R
    if Nmat > 1 % We only apply lots of matrices, when we don't care about y
    parfor a=1:Nmat %This parfor loop can be run in threaded environment
        [R(a), ~, ~, ~] = rco_fw_gt(matrices(:,:,a), Qvop_cell, true, 5e-4, 500);
        if compress
            [R(a), ~, ~] = lmax_diff_fw(matrices(:,:,a), Qvop_cell, 5e-4, 500, [], compress);
        else
            [R(a), ~, ~] = lmax_diff_fw(matrices(:,:,a), Qvop_cell, 1e-4, 5000, [], compress);
        end
    end
    else %If we care about y, we just provide a single matrix.
        if compress
            [R, y, ~] = lmax_diff_fw(matrices, Qvop_cell, 5e-4, 500, [], compress);
        else
            [R, y, ~] = lmax_diff_fw(matrices, Qvop_cell, 1e-4, 5000, [], compress);
        end
    end

    
    
return