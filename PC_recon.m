clear
clc
close all;

repo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(repo_root, 'utils'));
addpath(genpath(fullfile(repo_root, 'third_party', 'arrShow')));

%% read rawdata
rawdata_file = select_rawdata_base();
rawdata = readraw_r5_acc(rawdata_file);
kdata = squeeze(rawdata{1}); % row, col, slice, seg, channel
clear rawdata

%% ifft + sum of square
Idata_sum = sqrt(sum(abs(ifft3c(kdata)).^2, 5));

%% ifft + adaptative coil combination
Idata_ori = ifft3c(kdata);

smaps = Idata_ori(:, :, :, 1, :) ./  rss_coil(Idata_ori(:, :, :, 1, :), 5);  

IdataGT = squeeze(sum(Idata_ori .* conj(smaps), 5));
[row, col, slice, seg, channel]= size(Idata_ori);
center_row = round(row/4):(round(row*3/4)+1);
IdataGT = IdataGT(center_row,:,:,:,:,:);
as(IdataGT) % arrayShow, https://github.com/tsumpf/arrShow

PC_MRA_RL = IdataGT(:, :, :, 2)-IdataGT(:, :, :, 1);
max_PC_RL = squeeze(max(PC_MRA_RL, [], 3));
PC_MRA_AP = IdataGT(:, :, :, 3)-IdataGT(:, :, :, 1);
max_PC_AP = squeeze(max(PC_MRA_AP, [], 3));
PC_MRA_FH = IdataGT(:, :, :, 4)-IdataGT(:, :, :, 1);
max_PC_FH = squeeze(max(PC_MRA_FH, [], 3));
com = sqrt(PC_MRA_RL.*PC_MRA_RL + PC_MRA_AP.*PC_MRA_AP + PC_MRA_FH.*PC_MRA_FH);
max_com = squeeze(max(com, [], 3));
max_com = abs(max_com);
interpolation_factor = 3;
[x, y] = size(max_com);  
[X, Y] = meshgrid(1:y, 1:x); 
[Xq, Yq] = meshgrid(linspace(1, y, interpolation_factor*y), linspace(1, x, interpolation_factor*x));
max_com_interp = interp2(X, Y, max_com, Xq, Yq, 'cubic');
as(max_com_interp)

eps = 1e-10;
% Calculate phase difference
ref_data1 = IdataGT(:, :, :, 1); % row, col, slice, seg
ref_data = repmat(ref_data1, [1, 1, 1, 3]);
vel_data = IdataGT(:, :, :, 2:4);

phase_map_raw = reshape(angle(vel_data .* conj(ref_data)), ...
    [size(vel_data, 1), size(vel_data, 2), size(vel_data, 3), 1, size(vel_data, 4)]);
ref_mag = reshape(abs(ref_data), ...
    [size(ref_data, 1), size(ref_data, 2), size(ref_data, 3), 1, size(ref_data, 4)]);

% Fit and remove a first-order background phase plane in static tissue.
[phase_map_corr, background_phase, static_mask] = ...
    pc_background_phase_correct(phase_map_raw, ref_mag);

phase_map = reshape(phase_map_corr * 180 / pi, size(vel_data));
background_phase_deg = reshape(background_phase * 180 / pi, size(vel_data));
static_mask = reshape(static_mask, size(vel_data));
as(phase_map)


%%
function res = ifft3c(x)
    res = sqrt(size(x, 3)) * ifft(ifftshift(x, 3), [], 3);
    res = sqrt(size(res, 2)) * ifft(ifftshift(res, 2), [], 2);
    res = sqrt(size(res, 1)) * fftshift(ifft(ifftshift(res, 1), [], 1), 1);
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
