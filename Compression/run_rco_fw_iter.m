function R = run_rco_fw_iter(matrices, V_sub)
% This function is used to handle data between rco_fw_gt and the main
% compression algorithm function.
% This is an iterative version that does not use all VOPs, but iteratively finds a suitable subset.
N_iter = 100;
Nmat=size(matrices,3);
tol_SAR = 1e-5;

R=zeros(Nmat,1); %Initialize R

parfor a=1:Nmat %This parfor loop can be run in threaded environment
    if size(V_sub,3)>20
        VOP_temp = V_sub(:,:,1:20); %Put the first 20 VOPs in the starting set.
    else % If there are less than 20, take them all.
        VOP_temp = V_sub;
    end
    y0=[];
    for b = 1:N_iter
        [R(a), x, y0, ~] = rco_fw_gt_matrix(matrices(:,:,a), VOP_temp, true, 5e-4, 2000, y0);
        if R(a) < 1 % If matrix is dominated by the reduced set, we don't need to look any further
            break
        end
        SAR_full = real(pagemtimes(pagemtimes(x',V_sub),x));
        SAR_red = real(pagemtimes(pagemtimes(x',VOP_temp),x));
        SAR_higher = (SAR_full)/max(SAR_red)-1;
        SAR_single = real(x'*matrices(:,:,a)*x);
        if max(SAR_higher) < tol_SAR || SAR_single > SAR_full % We achieved convergence of the result with the reduced set.
            break
        end
        pos_to_add = (SAR_full)/max(SAR_red)-1>=tol_SAR; %Boolean array for SAR matrices that have to be added to set.
        num_new_VOPs = sum(pos_to_add);
        VOP_temp = cat(3,VOP_temp,V_sub(:,:,pos_to_add)) %Append all VOPs that were not covered.
        y0 = cat(1,y0,zeros(num_new_VOPs,1));
    end
    %VOPs_used = size(VOP_temp,3)/size(V_sub,3)*100;
    %disp([num2str(VOPs_used) ' %'])
end

if any(R==5)
    %disp('Undecided')
end


return
