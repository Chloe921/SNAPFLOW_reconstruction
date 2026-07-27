% Load a Philips raw-data pair and save the parsed workspace representation.
close all hidden;

repo_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo_root, 'utils'));

filename = select_rawdata_base();
rawdata = readraw_r5_acc(filename);

fprintf('saving data to disk...\n');
tic
save([filename, '.mat'], 'rawdata', '-v7.3');
toc
fprintf('saving data to disk done!\n');
