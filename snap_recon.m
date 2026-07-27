clear
clc
close all;

repo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(repo_root, 'utils'));
addpath(genpath(fullfile(repo_root, 'third_party', 'arrShow')));

%% read rawdata
rawdata_file = select_rawdata_base();
rawdata = readraw_r5_acc(rawdata_file);
kdata1 = squeeze(rawdata{1}); % row, col, slice, channel
kdata2 = squeeze(rawdata{2});
%%
Idata_sum1 = sqrt(sum(abs(ifft3c(kdata1)).^2, 4));
Idata_sum2 = sqrt(sum(abs(ifft3c(kdata2)).^2, 4));


Idata_ori1 = ifft3c(kdata1);
Idata_ori2 = ifft3c(kdata2);
smaps1 = Idata_ori1(:, :, :, :) ./  rss_coil(Idata_ori1(:, :, :,  :), 4);  
smaps2 = Idata_ori2(:, :, :, :) ./  rss_coil(Idata_ori2(:, :, :,  :), 4);  

IdataGT1 = squeeze(sum(Idata_ori1 .* conj(smaps1), 4));
IdataGT2 = squeeze(sum(Idata_ori2 .* conj(smaps1), 4));

[row, col, slice, channel]= size(Idata_ori1);
center_row = round(row/4):(round(row*3/4)+1);
IdataGT1 = IdataGT1(center_row,:,:);
IdataGT2 = IdataGT2(center_row,:,:);

interpolation_factor = 3;
out = psir_SNAP(IdataGT2(:, :, :), IdataGT1(:, :, :));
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

%%
function res = ifft3c(x)
    res = sqrt(size(x, 3)) * ifft(ifftshift(x, 3), [], 3);
    res = sqrt(size(res, 2)) * ifft(ifftshift(res, 2), [], 2);
    res = sqrt(size(res, 1)) * fftshift(ifft(ifftshift(res, 1), [], 1), 1);
end

function out = psir_SNAP(in1, in2)

    out = in1 .* conj(in2) ./ abs(in2);
end
