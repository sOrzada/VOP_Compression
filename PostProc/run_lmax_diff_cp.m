function [R,y] = run_lmax_diff_cp(matrices, V_sub, y0, compress)
% This function is used to handle data between lmax_diff_cp and the main
% compression algorithm function.

Nvop = size(V_sub,3);
Nmat=size(matrices,3);
Qvop_cell = cell(Nvop,1);
for a = 1:Nvop
    Qvop_cell{a}=(V_sub(:,:,a));
end


y=ones(Nvop,Nmat);
R=zeros(Nmat,1); %Initialize R
if Nmat > 1 % We only apply lots of matrices when we don't care about y
    parfor a=1:Nmat %This parfor loop can be run in threaded environment
        if compress
            [R(a), y(:,a),~] = lmax_diff_cp_prune(matrices(:,:,a), Qvop_cell, 1e-4, 250, [], true)
        else
            [R(a), y(:,a), ~] = lmax_diff_fw(matrices(:,:,a), Qvop_cell, 5e-12, 1000, [], compress);
        end
    end
else %If we care about y, we just provide a single matrix.
    if compress
        [R, y, ~] = lmax_diff_cp_prune(matrices, Qvop_cell, 5e-4, 500, [], compress);
    else
        [R, y, ~] = lmax_diff_cp(matrices, Qvop_cell, 1e-4, 300, [], false);
    end
end


return