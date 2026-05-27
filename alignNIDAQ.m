% Programmer: BA Toth

% Date: Augst 2021

% Purpose: function to align NIDAQ recording with FED ouput

function fedData = alignNIDAQ(filePath, data, ttlChannel)
% inputs:
    % filePath: location of CSV file
    % data: imported NIDAQ data
    % ttlChannel: channel in the NIDAQ that TTL pulses get sent to
    
% output: 
    % structure with aligned time as well as other FED outputs

% cutoff point for detecting TTL pulse
cutOff = .8;

% open and read file into MATLAB workspace
fid = fopen(filePath, 'rt', 'n', 'UTF8');
fread(fid,0, '*uint8');   %adjust the 2 to fit the UTF encoding
fileContent = fread(fid, [1 inf], '*char');

% check to see if any of the pellet drops timed out and if so, replace
% 'Timed_out' in the file with 'nan' to prevent errors
checkString = strfind(fileContent, 'Timed_out');

if checkString
    for i = 1:numel(checkString)
        fileContent(checkString(1)) = 'n';
        fileContent(checkString(1) + 1) = 'a';
        fileContent(checkString(1) + 2) = 'n';
        fileContent(checkString(1) + 3:checkString + 8) = [];

        dataCell = textscan(fileContent, ...
            '%{MM/dd/uuuu HH:mm:ss}D %f %f %s %f %f %f %f %s %s %f %f %f %f %f %f', ...
            'Delimiter', ',', 'HeaderLines', 1);

        checkString = strfind(fileContent, 'Timed_out');
    end
else
    dataCell = textscan(fileContent, ...
            '%{MM/dd/uuuu HH:mm:ss}D %f %f %s %f %f %f %f %s %s %f %f %f %f %f %f', ...
            'Delimiter', ',', 'HeaderLines', 1);
end

% convert CSV time into NIDAQ time
time = dataCell{:, 1};
datetimeConv = datenum(char(time(~isnat(time))), 'mm/dd/yyyy HH:MM:SS');
datetimeConv = 24 * 3600 * datetimeConv;
datetimeCorr = (datetimeConv - datetimeConv(1)) * 1000;

% align NIDAQ to TTL pulse
alignTo = find(diff(data(:, ttlChannel)) > cutOff);

fedData.datetimeSync = datetimeCorr + alignTo(1);

% output the other parameters from the FED
fedData.event = dataCell{:, 9};
fedData.activePoke = dataCell{:, 10};
fedData.leftPoke = dataCell{:, 11};
fedData.rightPoke = dataCell{:, 12};
fedData.pelletCount = dataCell{:, 13};
fedData.blockPelletCount = dataCell{:, 14};
fedData.retrieval = dataCell{:, 15};
fedData.pokeTime = dataCell{:, 16};

% stupid addition I need for some reason
fedData.event = fedData.event(1:2:end);
fedData.activePoke = fedData.activePoke(1:2:end);
fedData.leftPoke = fedData.leftPoke(1:2:end);
fedData.rightPoke = fedData.rightPoke(1:2:end);
fedData.pelletCount = fedData.pelletCount(1:2:end);
fedData.blockPelletCount = fedData.blockPelletCount(1:2:end);
fedData.retrieval = fedData.retrieval(1:2:end);
fedData.pokeTime = fedData.pokeTime(1:2:end);

end