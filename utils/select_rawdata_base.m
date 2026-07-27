function rawdataBase = select_rawdata_base()
%SELECT_RAWDATA_BASE Select the .list member of a Philips raw-data pair.
%
% readraw_r5_acc expects the shared path and filename stem of a matching
% .list/.data pair. The two files must be stored in the same directory.

[fileName, filePath] = uigetfile( ...
    {'*.list', 'Philips raw-data list (*.list)'}, ...
    'Select the raw-data .list file');

if isequal(fileName, 0)
    error('SNAPFLOW:NoRawDataSelected', 'No raw-data file was selected.');
end

[~, fileStem, fileExtension] = fileparts(fileName);
if ~strcmpi(fileExtension, '.list')
    error('SNAPFLOW:InvalidRawDataFile', ...
        'Select the .list member of the matching .list/.data pair.');
end

rawdataBase = fullfile(filePath, fileStem);

if ~isfile([rawdataBase, '.data'])
    error('SNAPFLOW:MissingRawDataPair', ...
        'The matching .data file was not found next to the selected .list file.');
end
end
