clear
clc
close all;

repo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(repo_root, 'utils'));
addpath(genpath(fullfile(repo_root, 'third_party', 'arrShow')));

%% read rawdata
rawdata_file = select_rawdata_base();
rawdata = readraw_r5_acc(rawdata_file);
kdata = squeeze(rawdata{1}); % row, col, slice, dyn, seg, channel
clear rawdata

%% ifft + sum of square
Idata_sum = sqrt(sum(abs(ifft3c(kdata)).^2, 6));

%% ifft + adaptative coil combination
Idata_ori = ifft3c(kdata);

smaps1 = Idata_ori(:, :, :, 1, 1, :) ./  rss_coil(Idata_ori(:, :, :, 1, 1, :), 6);  
smaps2 = Idata_ori(:, :, :, 1, 2, :) ./ rss_coil(Idata_ori(:, :, :, 1, 2, :), 6); 

IdataGT1 = squeeze(sum(Idata_ori .* conj(smaps1), 6));
[row, col, slice, dyn, seg, channel]= size(Idata_ori);
center_row = round(row/4):(round(row*3/4)+1);
IdataGT1 = IdataGT1(center_row,:,:,:,:,:);
as(IdataGT1) % arrayShow, https://github.com/tsumpf/arrShow
IdataGT2 = squeeze(sum(Idata_ori .* conj(smaps2), 6));
IdataGT2 = IdataGT2(center_row,:,:,:,:,:);
as(IdataGT2)

% ASL component
ASL_mra = IdataGT2(:, :, :, 2, 1)-IdataGT2(:, :, :, 1, 1);
max_projection1 = squeeze(max(ASL_mra, [], 1));
max_projection2 = squeeze(max(ASL_mra, [], 2));
max_projection3 = squeeze(max(ASL_mra, [], 3));

max_projection1 = abs(max_projection1);
max_projection2 = abs(max_projection2);
max_projection3 = abs(max_projection3);
interpolation_factor = 3;
[x, y] = size(max_projection1);  
[X, Y] = meshgrid(1:y, 1:x); 
[Xq, Yq] = meshgrid(linspace(1, y, interpolation_factor*y), linspace(1, x, interpolation_factor*x));
max_projection1_interp = interp2(X, Y, max_projection1, Xq, Yq, 'cubic');
as(max_projection1_interp)
[x, y] = size(max_projection2);  
[X, Y] = meshgrid(1:y, 1:x); 
[Xq, Yq] = meshgrid(linspace(1, y, interpolation_factor*y), linspace(1, x, interpolation_factor*x));
max_projection2_interp = interp2(X, Y, max_projection2, Xq, Yq, 'cubic');
as(max_projection2_interp)
[x, y] = size(max_projection3);  
[X, Y] = meshgrid(1:y, 1:x); 
[Xq, Yq] = meshgrid(linspace(1, y, interpolation_factor*y), linspace(1, x, interpolation_factor*x));
max_projection3_interp = interp2(X, Y, max_projection3, Xq, Yq, 'cubic');
as(max_projection3_interp)

% SNAP component
out = psir_SNAP(IdataGT2(:, :, :, 1, 1), IdataGT2(:, :, :, 1, 2));
out3 = imresize3(out, 3, 'cubic');
as(out3);
out_real = real(out);
min_projection1 = squeeze(min(out_real, [], 1));  

[x, y] = size(min_projection1);  
[X, Y] = meshgrid(1:y, 1:x); 
[Xq, Yq] = meshgrid(linspace(1, y, interpolation_factor*y), linspace(1, x, interpolation_factor*x));
min_projection1_interp = interp2(X, Y, min_projection1, Xq, Yq, 'cubic');
as(min_projection1_interp)
min_projection2 = squeeze(min(out_real, [], 2));  

[x, y] = size(min_projection2);  
[X, Y] = meshgrid(1:y, 1:x); 
[Xq, Yq] = meshgrid(linspace(1, y, interpolation_factor*y), linspace(1, x, interpolation_factor*x));
min_projection2_interp = interp2(X, Y, min_projection2, Xq, Yq, 'cubic');
as(min_projection2_interp)
min_projection3 = squeeze(min(out_real, [], 3));  

[x, y] = size(min_projection3);     
[X, Y] = meshgrid(1:y, 1:x); 
[Xq, Yq] = meshgrid(linspace(1, y, interpolation_factor*y), linspace(1, x, interpolation_factor*x));
min_projection3_interp = interp2(X, Y, min_projection3, Xq, Yq, 'cubic');
as(min_projection3_interp)
 
% PC component
PC_MRA_RL = IdataGT2(:, :, :, 1, 3)-IdataGT2(:, :, :, 1, 1);
max_PC_RL = squeeze(max(PC_MRA_RL, [], 3));
PC_MRA_AP = IdataGT2(:, :, :, 1, 4)-IdataGT2(:, :, :, 1, 2);
max_PC_AP = squeeze(max(PC_MRA_AP, [], 3));
PC_MRA_FH = IdataGT2(:, :, :, 2, 2)-IdataGT2(:, :, :, 1, 2);
max_PC_FH = squeeze(max(PC_MRA_FH, [], 3));
com = sqrt(abs(PC_MRA_RL).^2 + abs(PC_MRA_AP).^2 + abs(PC_MRA_FH).^2);
max_com = squeeze(max(com, [], 3));
max_com=abs(max_com);
[x, y] = size(max_com);     
[X, Y] = meshgrid(1:y, 1:x); 
[Xq, Yq] = meshgrid(linspace(1, y, interpolation_factor*y), linspace(1, x, interpolation_factor*x));
max_com_interp = interp2(X, Y, max_com, Xq, Yq, 'cubic');
as(max_com_interp)

ref_data1 = IdataGT2(:, :, :, 1, 1);
ref_data2 = IdataGT2(:, :, :, 1, 2);
ref_data1_rep = repmat(ref_data1, [1, 1, 1, 1, 4]);
ref_data2_rep = repmat(ref_data2, [1, 1, 1, 1, 4]);

vel_data_dyn1 = IdataGT2(:, :, :, 1, 3:4);
vel_data_dyn1_2 = IdataGT2(:, :, :, 2, 1:2);
vel_data_dyn2 = IdataGT2(:, :, :, 1, 3:4);
vel_data_dyn2_2 = IdataGT2(:, :, :, 2, 1:2);

vel_data1 = cat(5, vel_data_dyn1, vel_data_dyn1_2);
vel_data2 = cat(5, vel_data_dyn2, vel_data_dyn2_2);
phase_map1_raw = angle(vel_data1 .* conj(ref_data1_rep));
phase_map2_raw = angle(vel_data2 .* conj(ref_data2_rep));

% Fit and remove a first-order background phase plane in static tissue.
[phase_map1_corr, background_phase1, static_mask1] = ...
    pc_background_phase_correct(phase_map1_raw, abs(ref_data1_rep));
[phase_map2_corr, background_phase2, static_mask2] = ...
    pc_background_phase_correct(phase_map2_raw, abs(ref_data2_rep));

phase_map1 = phase_map1_corr * 180 / pi;
phase_map2 = phase_map2_corr * 180 / pi;
background_phase1_deg = background_phase1 * 180 / pi;
background_phase2_deg = background_phase2 * 180 / pi;

as(phase_map1)
as(phase_map2)


%%
function res = ifft3c(x)
    res = sqrt(size(x, 3)) * ifft(ifftshift(x, 3), [], 3);
    res = sqrt(size(res, 2)) * ifft(ifftshift(res, 2), [], 2);
    res = sqrt(size(res, 1)) * fftshift(ifft(ifftshift(res, 1), [], 1), 1);
end

%%
function out = psir_SNAP(in1, in2)
    out = in1 .* conj(in2) ./ abs(in2);
end

%%
function [phaseCorrected, backgroundPhase, staticMask] = ...
    pc_background_phase_correct(phaseRaw, referenceMagnitude)
% Remove slowly varying PC background phase using a per-slice 2-D plane.

phaseSize = size(phaseRaw);
phaseSize(end+1:5) = 1;
phaseCorrected = zeros(phaseSize, 'like', phaseRaw);
backgroundPhase = zeros(phaseSize, 'like', phaseRaw);
staticMask = false(phaseSize);

[xGrid, yGrid] = ndgrid(1:phaseSize(1), 1:phaseSize(2));
for encodingIdx = 1:phaseSize(5)
    for sliceIdx = 1:phaseSize(3)
        phaseSlice = phaseRaw(:, :, sliceIdx, 1, encodingIdx);
        magnitudeSlice = referenceMagnitude(:, :, sliceIdx, 1, encodingIdx);

        finiteMagnitude = magnitudeSlice(isfinite(magnitudeSlice));
        if isempty(finiteMagnitude)
            phaseCorrected(:, :, sliceIdx, 1, encodingIdx) = phaseSlice;
            continue;
        end

        sortedMagnitude = sort(finiteMagnitude(:));
        thresholdIdx = max(1, round(0.40 * numel(sortedMagnitude)));
        magnitudeThreshold = sortedMagnitude(thresholdIdx);
        initialMask = isfinite(phaseSlice) & magnitudeSlice >= magnitudeThreshold;

        if any(initialMask(:))
            centerPhase = median(phaseSlice(initialMask));
            lowVelocityMask = ...
                abs(angle(exp(1i * (phaseSlice - centerPhase)))) < pi / 3;
            fitMask = initialMask & lowVelocityMask;
        else
            fitMask = initialMask;
        end

        if nnz(fitMask) >= 50
            designMatrix = [ones(nnz(fitMask), 1), ...
                double(xGrid(fitMask)), double(yGrid(fitMask))];
            coefficients = designMatrix \ double(phaseSlice(fitMask));
            fittedBackground = coefficients(1) + coefficients(2) * xGrid + ...
                coefficients(3) * yGrid;
        elseif any(initialMask(:))
            fittedBackground = ...
                median(phaseSlice(initialMask)) * ones(size(phaseSlice));
        else
            fittedBackground = zeros(size(phaseSlice));
        end

        backgroundPhase(:, :, sliceIdx, 1, encodingIdx) = fittedBackground;
        phaseCorrected(:, :, sliceIdx, 1, encodingIdx) = ...
            angle(exp(1i * (phaseSlice - fittedBackground)));
        staticMask(:, :, sliceIdx, 1, encodingIdx) = fitMask;
    end
end
end
