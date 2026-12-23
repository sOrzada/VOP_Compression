function R = run_lmax_cp_iter(matrices, V_sub)
% Driver for lmax_diff_cp_prune_active, analogous to run_rco_fw_iter.
%   matrices : Nc x Nc x Nmat array of matrices to test
%   V_sub    : Nc x Nc x m array of all VOPs
%   R(a)     : 0 if dominated, 10 if not dominated, 5 if undecided

Nmat = size(matrices,3);
R = zeros(Nmat,1);

parfor a = 1:Nmat
    [decision, ~, ~] = lmax_diff_cp_prune_active( ...
        matrices(:,:,a), V_sub, 1e-6, 300, 200, 1e-4, 20, 100);
    if decision == -1
        R(a) = 0;          % dominated  (maps to "below 1" like run_rco_fw_iter)
    else
        R(a) = decision;   % 10 or 5
    end
end
end