% Example Code to use Hybrid Compression Algorithm
% Written by Stephan Orzada at the German Cancer Research Center (DKFZ)

% This is an example of how to start the compression algorithm.
% There are two example datasets one in square and one in triangular
% format. (Square matrices can be reformatted to triangular form with the
% "format_sq2tri" function, either with single matrices or arrays of
% matrices, like matlab's "page*" functions.)
% The output of the compression function is a file containing the VOPs as
% well as other information on the compression, for example timings and the
% the positions of the VOPs in the original full set.

%%%% User Defined Variables %%%%%
%filename_in='V_full.mat'; %Filename of matrices in triangular format.
filename_in='C:\Matlab\VOPs\VOP_SOR\Test_set_single_100k.mat'; %Filename of matrices in triangular format.

start_Overestimation = 10;   % Overestimation for first iteration in (%) of SAR_wc
divider_Step = (0.5)^(1/3);  % After each iteration, the overestimation is multiplied with this factor

% Example for options:
options=[];
options.name_save='100k';
options.max_number_VOPs=250;
options.max_iter=10;
options.algorithm = 'lmax_diff_fw'; %'lmax_diff_fw' is Frank-Wolfe algorithm on Lee's criterion, fast and globally optimal. Use 'fmincon' for legacy solver. Use "FW" for Frank-Wolfe solver on Vincents Criterion.
options.N_vop_switch=10;
% options.continueFile='VOP_SOR_Example_8ch_0.2.mat';

% % The following are standard values, to which the function reverts, if no
% % other values are provided:

% options.useGPU=false;
% options.block_size_max=100;
% options.block_size_2=50000;
% options.numMat4Pageeig=30000;
% options.numMat4GPU=100000;
% options.OverestimationMatrixType='Global';
% options.OverestimationMatrix=[];




%%%% Program %%%%

start_Overestimation = start_Overestimation /100;

VOP_compression_iterative_Hybrid_tri(filename_in,start_Overestimation,divider_Step,options)
