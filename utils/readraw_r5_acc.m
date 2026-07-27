function [rawdata,Kosf,Isize] = readraw_r5_acc(filename,coilname)
% Input:
%       filename: 'raw_*'
%       coilname: 'Q-Body'
% Output:
%       rawdata: dimension is in the format of 
%               'nkx x nky x nkz x ndyn x ncard x necho x nloc x next1 x next2 x nsa x nrf x nc'
%               for each mix data
% 
% Modified by Zhensen Sen @ UW, 2018
% ONLY tested on some sequences, e.g. SNAP, GoalSNAP, SENSERef, FFE-T1W
%

%% Read loop parameters
fprintf('reading loop parameters...\n');
tic
fid_list = fopen([filename,'.list'],'r');
content_list = textscan(fid_list,'%s','delimiter','\n','whitespace','');

data_start = find(cellfun('isempty',strfind(content_list{1},'START OF DATA VECTOR INDEX')) ~= 1);
data_end = find(cellfun('isempty',strfind(content_list{1},'END OF DATA VECTOR INDEX')) ~= 1);
while(1)
	data_start = data_start + 1;
	cel = textscan(content_list{1}{data_start},'%s');
	if(strcmp('STD',cel{1}{1})) || (strcmp('NOI',cel{1}{1}))
		break;
	end
	if data_start == data_end
		error('No valid data found according to *.list file!');
	end
end
while(1)
	data_end = data_end - 1;
	cel = textscan(content_list{1}{data_end},'%s');
	if(strcmp('STD',cel{1}{1})) || (strcmp('NOI',cel{1}{1}))
		break;
	end
	if data_start == data_end
		error('No valid data found according to *.list file!');
	end
end

% To run faster, remove the lines no longer used later
content_list{1}(data_start:data_end) = []; 

nmix = read_parval(content_list,'number_of_mixes');
if((nargin == 1) || ~strcmp(coilname,'Q-Body'))
    nc = read_parval(content_list,'number of coil channels');
else
    nc = 1;
end

ndim = read_parval(content_list,'number_of_encoding_dimensions',0);
Ksize = zeros(nmix,12);
Kosf = zeros(nmix,ndim);
Isize = zeros(nmix,ndim);
start = zeros(nmix,3);
for idx_mix = 1:nmix
    ndim = read_parval(content_list,'number_of_encoding_dimensions',idx_mix-1);
    ndyn = read_parval(content_list,'number_of_dynamic_scans',idx_mix-1);
    ncard = read_parval(content_list,'number_of_cardiac_phases',idx_mix-1);
    necho = read_parval(content_list,'number_of_echoes',idx_mix-1);
    nloc = read_parval(content_list,'number_of_locations',idx_mix-1);
    next1 = read_parval(content_list,'number_of_extra_attribute_1_values',idx_mix-1);
    next2 = read_parval(content_list,'number_of_extra_attribute_2_values',idx_mix-1);
    nsa = read_parval(content_list,'number_of_signal_averages',idx_mix-1);
%     nrf = read_parval(content_list,'number_of_rf_echoes',idx_mix-1);
%     if(isempty(nrf) || (ndim >= 3))
%         nrf = 1;
%     end
    nrf = 1;
    switch ndim
        case 1
            nkx = read_parval(content_list,'kx_range',idx_mix-1,2);
            nky = [0,0];
            nkz = [0,0];
            
            kosf = read_parval(content_list,'kx_oversample_factor',idx_mix-1);
            
            isize = read_parval(content_list,'X-resolution',idx_mix-1);
        case 2 
            nkx = read_parval(content_list,'kx_range',idx_mix-1,2);
            nky = read_parval(content_list,'ky_range',idx_mix-1,2);
            nkz = [0,0];
            
            kosf(1) = read_parval(content_list,'kx_oversample_factor',idx_mix-1);
            kosf(2) = read_parval(content_list,'ky_oversample_factor',idx_mix-1);
            
            isize(1) = read_parval(content_list,'X-resolution',idx_mix-1);
            isize(2) = read_parval(content_list,'Y-resolution',idx_mix-1);
        case 3
            nkx = read_parval(content_list,'kx_range',idx_mix-1,2);
            nky = read_parval(content_list,'ky_range',idx_mix-1,2);
            nkz = read_parval(content_list,'kz_range',idx_mix-1,2);
            
            kosf(1) = read_parval(content_list,'kx_oversample_factor',idx_mix-1);
            kosf(2) = read_parval(content_list,'ky_oversample_factor',idx_mix-1);
            kosf(3) = read_parval(content_list,'kz_oversample_factor',idx_mix-1);
            
            isize(1) = read_parval(content_list,'X-resolution',idx_mix-1);
            isize(2) = read_parval(content_list,'Y-resolution',idx_mix-1);
            isize(3) = read_parval(content_list,'Z-resolution',idx_mix-1);
    end
    Ksize(idx_mix,:) = [diff(nkx)+1,diff(nky)+1,diff(nkz)+1,ndyn,ncard,necho,nloc,next1,next2,nsa,nrf,nc];
    Kosf(idx_mix,:) = kosf;
    Isize(idx_mix,:) = isize;
    start(idx_mix,:) = [nkx(1);nky(1);nkz(1)];
end

if((nargin == 1) || ~strcmp(coilname,'Q-Body'))
    % This part has been edited by zhensen chen
    str = content_list{1}{cellfun('isempty',strfind(content_list{1},'coil_channel_combination')) ~= 1};
    cel = textscan(str,'%s');
    chan_bitmask = cel{1}{end};
    chan_bitmask = chan_bitmask(end:-1:1);
    chan_pos = find(chan_bitmask == '1');
    
    chan_ind_base = zeros(1, length(chan_bitmask));
    chan_ind_base(chan_pos) = 1:length(chan_pos);
else
    disp('Warning: Please check the channel index base!!!!')
    chan_ind_base = 27;% TO BE DETERMINED
end

toc
fprintf('reading loop parameters done!\n\n');

%% Read data labels
fprintf('reading data labels (indexes)...\n');
tic
frewind(fid_list) 
% read all data labels at a time, rather than using for loop
% NOTE: do not use "single" data type for indexes. This may cause errors in
% indexing some elements, especially when you are reading very large
% rawdata. Therefore, here I use "%n" rather than "%f" for data_label
cel_data = textscan(fid_list, ['%s',repmat('%n',[1,20])], data_end - data_start + 1, 'CollectOutput', 1, 'HeaderLines',data_start - 1);
fclose(fid_list);
data_type = cel_data{1};
data_label = cel_data{2};
clear cel_data

STD_mask = strcmp(data_type,'STD');
data_label = data_label(STD_mask,:);
echo_data_size = data_label(:,end - 1);
data_offset = data_label(:,end);

% do some check
echo_data_size = unique(echo_data_size);
if length(echo_data_size) > 1
	error('All readouts are expected to have the same number of sampling points!');
end
if length(unique(diff(data_offset))) > 1
	error('The data are expected to be stored sequentially!');
end

nr_echo_data = size(data_label,1);
% data_label = single(data_label); % may cause error
mix_lab = data_label(:,1) + 1;
dyn_lab = data_label(:,2) + 1;
card_lab = data_label(:,3) + 1;
echo_lab = data_label(:,4) + 1;
loca_lab = data_label(:,5) + 1;
chan_lab = (chan_ind_base(data_label(:,6) + 1))';
extr1_lab = data_label(:,7) + 1;
extr2_lab = data_label(:,8) + 1;
ky_lab = data_label(:,9) - start(mix_lab,2) + 1;
kz_lab = data_label(:,10) - start(mix_lab,3) + 1;
aver_lab = data_label(:,12) + 1;
%         rf_lab = data_label(:,14) + 1;
%         if(ndim >= 3)
%             rf_lab = 1;
%         end
rf_lab = ones(nr_echo_data, 1);
clear data_label

raw_data_size_ori = [max(Ksize,[],1),nmix];

% We are going to use the above labels to calculate indexes, which then can
% be used to read all echo data at the same time. However, when calculating
% the indexes, even the subscripts (i.e. labels) array may cost much memory, 
% so we should be careful not to exceed the avaiable memory. Here, we
% calculate an indexes array by ignoring the kx dimension first, and then 
% expand the array for including the kx dimension.

% Here is THE OLD IMPLEMENTATION. Seems this does not help reduce memory cost.
% raw_data_size = [max(Ksize(:,2:end),[],1),nmix]; % not include kx
% raw_data_size(raw_data_size == 1) = [];
% ind_str = 'ky_lab';
% if ~((length(unique(kz_lab)) == 1) && (unique(kz_lab) == 1))
%     ind_str = [ind_str, ', kz_lab'];
% end
% if ~((length(unique(dyn_lab)) == 1) && (unique(dyn_lab) == 1))
%     ind_str = [ind_str, ', dyn_lab'];
% end
% if ~((length(unique(card_lab)) == 1) && (unique(card_lab) == 1))
%     ind_str = [ind_str, ', card_lab'];
% end
% if ~((length(unique(echo_lab)) == 1) && (unique(echo_lab) == 1))
%     ind_str = [ind_str, ', echo_lab'];
% end
% if ~((length(unique(loca_lab)) == 1) && (unique(loca_lab) == 1))
%     ind_str = [ind_str, ', loca_lab'];
% end
% if ~((length(unique(extr1_lab)) == 1) && (unique(extr1_lab) == 1))
%     ind_str = [ind_str, ', extr1_lab'];
% end
% if ~((length(unique(extr2_lab)) == 1) && (unique(extr2_lab) == 1))
%     ind_str = [ind_str, ', extr2_lab'];
% end
% if ~((length(unique(aver_lab)) == 1) && (unique(aver_lab) == 1))
%     ind_str = [ind_str, ', aver_lab'];
% end
% if ~((length(unique(rf_lab)) == 1) && (unique(rf_lab) == 1))
%     ind_str = [ind_str, ', rf_lab'];
% end
% if ~((length(unique(chan_lab)) == 1) && (unique(chan_lab) == 1))
%     ind_str = [ind_str, ', chan_lab'];
% end
% if ~((length(unique(mix_lab)) == 1) && (unique(mix_lab) == 1))
%     ind_str = [ind_str, ', mix_lab'];
% end
% eval(['data_idx = sub2ind(raw_data_size, ',ind_str,');']);

raw_data_size = [max(Ksize(:,2:end),[],1),nmix]; % not include kx
data_idx = sub2ind(raw_data_size,ky_lab, kz_lab, dyn_lab, card_lab, echo_lab, loca_lab, extr1_lab, extr2_lab, aver_lab, rf_lab, chan_lab, mix_lab);
clear kx_lab ky_lab kz_lab dyn_lab card_lab echo_lab loca_lab extr1_lab extr2_lab aver_lab rf_lab chan_lab mix_lab

% now, expand the index array to include the kx dimension
data_idx = (data_idx - 1) * Ksize(1,1)+ 1;
data_idx = repmat(data_idx,[1, Ksize(1,1)]) + repmat([0:Ksize(1,1)-1], [nr_echo_data,1]);
data_idx = data_idx';
data_idx = data_idx(:);

toc
fprintf('reading data labels (indexes) done!\n\n');

%% Read rawdata
fprintf('reading rawdata...\n');
tic
raw_data = zeros(raw_data_size_ori,'single');
fid_data = fopen([filename,'.data'],'r','ieee-le');
fseek(fid_data, data_offset(1,end) , 'bof'); 
tmp = fread (fid_data, nr_echo_data * Ksize(1,1) * 2, 'float' ); % read all echo data together, without using for loop
fclose(fid_data);

tmp = single(tmp);
tmp = tmp(1:2:end) + sqrt(-1) * tmp(2:2:end); 
% if length(tmp) ~= (nr_echo_data * Ksize(1,1))
%    error('Length of data different from expected!') 
% end
% tmp = single(tmp);
raw_data(data_idx) = tmp; % use the index array to put data in the correct position
clear tmp data_idx

rawdata = cell(1,nmix);
for idx_mix = 1:nmix
    rawdata{idx_mix} = raw_data(1:Ksize(idx_mix,1), 1:Ksize(idx_mix,2),...
        1:Ksize(idx_mix,3), 1:Ksize(idx_mix,4), 1:Ksize(idx_mix,5),...
        1:Ksize(idx_mix,6), 1:Ksize(idx_mix,7), 1:Ksize(idx_mix,8),...
        1:Ksize(idx_mix,9), 1:Ksize(idx_mix,10), 1:Ksize(idx_mix,11),...
        1:Ksize(idx_mix,12), idx_mix);
end
clear raw_data

toc
fprintf('reading rawdata done!\n\n');

function val = read_parval(content_list,fieldname,mix,num)
val = [];
if(nargin < 1)
    error('');
elseif(nargin == 2)
    str = content_list{1}{cellfun('isempty',strfind(content_list{1},fieldname)) ~= 1};
    cel = textscan(str,'%s');
    val = str2double(cel{1}{end});
elseif(nargin == 3)
    idx = find(cellfun('isempty',strfind(content_list{1},fieldname)) ~= 1);
    for i = 1:numel(idx)
        str = content_list{1}{idx(i)};
        cel = textscan(str,'%s');
        mix_val = str2double(cel{1}{2});
        if(mix_val == mix)
            val = str2double(cel{1}{end});
            return;
        end
    end
elseif(nargin == 4)
    idx = find(cellfun('isempty',strfind(content_list{1},fieldname)) ~= 1);
    for i = 1:numel(idx)
        str = content_list{1}{idx(i)};
        cel = textscan(str,'%s');
        mix_val = str2double(cel{1}{2});
        if(mix_val == mix)
            if(num >= 1)
                val = zeros(1,num);
                for j = 1:num
                    val(j) = str2double(cel{1}{end-num+j});
                end
                return;
            else
                error('');
            end
        end
    end
else
    error('');
end

