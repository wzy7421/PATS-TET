function data = load_measured_signals(directory)
%LOAD_MEASURED_SIGNALS Stores the selected data from the directory into the
%cell array 'data'.
%   INPUT
%       directory:  directory of the measured signals
%   OUTPUT
%       data =      {channel1, channel2, pressure, time,'01'     -> of testperson 01
%                    channel1, channel2, ...     ,     ,'02'}    -> of testperson ...
%

% load all measured signals
files = dir(directory);
fileIndex = find(~[files.isdir]);
n = length(fileIndex);
data = cell(n,5);
for i = 1:n
    fileName = files(fileIndex(i)).name;
    no = fileName(end-4);
    t = readtable(fullfile(directory, fileName));
    data{i,1} = t.Ch1_mV;
    data{i,2} = t.Ch2_mV;
    data{i,3} = t.Pressure_kPa;
    data{i,4} = t.Time_ms;
    data{i,5} = no;
end

