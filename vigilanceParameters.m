% Programmer: BA Toth

% Date: Augst 2021

% Purpose: script to handle output parameters from the rPVT 

function vigilanceData = vigilanceParameters(data, trialPeriod)
% inputs: 
    % data: CSV file imported as a table
    % trialPeriod: the total time that the mouse has to correctly poke for
    % a reward (eg, random poke training will have a trial period of 30 s
    % while the rPVT will have a trial period of 3 s
    
% output:
    % structure with the following parameters: poke duration, retrieval
    % time, latency, accuracy, engagement, premature rate, and poke
    % preference
% keyboard
% variable instantiation
trialPeriod = seconds(trialPeriod);
correctResponses = 0;
incorrectResponses = 0;
omissions = 0;

% log number of right and left pokes
numberRightPokes = numel(find(data.Event == "Right"));
numberLeftPokes = numel(find(data.Event == "Left"));

% find poke duration
pokeDuration = data{:, 15};
pokeDuration = rmmissing(pokeDuration);
vigilanceData.avgPokeDuration = mean(pokeDuration);

% find retrieval time
retrievalTime = data{:, 14};
retrievalTime = rmmissing(retrievalTime);
vigilanceData.avgRetrievalTime = mean(retrievalTime);

% find times where the light was on and when pokes occurred 
getTimes = data{:, 1};
lightOnsetTime = getTimes(data.Event == "Right light" | ...
    data.Event == "Left light");
allPokeTimes = getTimes(data.Event == "Right" | data.Event == "Left");

%% for jank CSV files
% for i=1:size(getTimes,1); test(i,:)=getTimes{i}(end-6:end); end
% dt=datetime(test,'InputFormat','HH:mm:ss');
% getTimes=dt;
% lightOnsetTime = getTimes(data.Event == "Right light" | ...
% data.Event == "Left light");
% allPokeTimes = getTimes(data.Event == "Right" | data.Event == "Left");
% dt=cellstr(datestr(dt));
% data(:,1)=dt;
% data.("MM:DD:YYYY hh:mm:ss")=datetime(data.("MM:DD:YYYY hh:mm:ss"),'InputFormat','dd-MMM-yyyy HH:mm:ss');

%% iterate through the data to parse out different conditions
for i = 1:height(data)
    if i + 1 > height(data)
    % if the event matches the active poke and a pellet is dropped,
    % count it as a correct response
    elseif data{i + 1, 8} == "Pellet"
        correctResponses = correctResponses + 1;
        correctResponseTime(i, :) = data{i, 1}; 
    end
    
    if i + 1 > height(data)
    % if a poke is wrong and occurs within the trial period, count it
    % as an incorrect response
    elseif data{i, 8} == "Right light" && data{i + 1, 8} == "Left" ...
            && data{i + 1, 1} - data{i, 1} < trialPeriod
        incorrectResponses = incorrectResponses + 1;
        incorrectResponseTime(i, :) = data{i, 1};
    elseif data{i, 8} == "Left light" && data{i + 1, 8} == "Right" ...
            && data{i + 1, 1} - data{i, 1} < trialPeriod
        incorrectResponses = incorrectResponses + 1;
        incorrectResponseTime(i, :) = data{i, 1};
    end
    
    if i + 1 > height(data)
    % if a tone is logged immediately after a light, count it as an
    % omission
    elseif data{i, 8} == "Right light" && data{i + 1, 8} == "Tone"
        omissions = omissions + 1;
    elseif data{i, 8} == "Left light" && data{i + 1, 8} == "Tone"
        omissions = omissions + 1;
    end
end

%% remove zeros from array
correctResponseTime = rmmissing(correctResponseTime);

% loop through when correct pokes were made and find the corresponding
% light onset to that poke 
for i = 1:length(correctResponseTime)
    % find all light onset times less than or equal to the current response
    temp = find(lightOnsetTime(:, 1) <= correctResponseTime(i, 1));
    temp = temp(end); % take the last one and assign it to the new array
    correctLightOnset(i, :) = lightOnsetTime(temp, 1);
end

% find the average time to a correct poke after light onset
correctResponseLatencies = seconds(correctResponseTime - correctLightOnset);
vigilanceData.avgCorrectLatency = mean(correctResponseLatencies);

% same as above but for incorrect responses; will only need to do if the
% mouse makes incorrect responses, will not calculate otherwise
if exist('incorrectResponseTime', 'var')
    incorrectResponseTime = rmmissing(incorrectResponseTime);
    
    for i = 1:length(incorrectResponseTime)
        temp = find(lightOnsetTime(:, 1) <= incorrectResponseTime(i, 1));
        temp = temp(end);
        incorrectLightOnset(i, :) = lightOnsetTime(temp, 1);
    end
    
    incorrectResponseLatencies = seconds(incorrectResponseTime - incorrectLightOnset);
    avgIncorrectLatency = mean(incorrectResponseLatencies);
end

% determine number of premature responses by taking the total number of
% pokes minus the sum of correct and incorrect pokes
prematureResponses = numel(allPokeTimes) - ...
    (correctResponses + incorrectResponses);

if prematureResponses ~= 0
    for i = 1:height(data)
        if i + 1 > height(data)
        elseif data{i, 8} == "Tone" && data{i + 1, 8} == "Right"
            premature_tone(i, :) = data{i, 1};
            premature_poke(i, :) = data{i + 1, 1};
        elseif data{i, 8} == "Tone" && data{i + 1, 8} == "Left"
            premature_tone(i, :) = data{i, 1};
            premature_poke(i, :) = data{i + 1, 1};
        end
    end

    premature_tone = rmmissing(premature_tone);
    premature_poke = rmmissing(premature_poke);

    premature_lat  = seconds(premature_poke - premature_tone);

    vigilanceData.est_FA_rate = (sum(premature_lat > 3)) / prematureResponses;
end

% output relevant vigilance parameters
vigilanceData.accuracy = correctResponses / (correctResponses + incorrectResponses);
vigilanceData.engagment = (correctResponses + incorrectResponses) / ...
    (correctResponses + incorrectResponses + omissions);
vigilanceData.prematureRate = prematureResponses / ... 
    (correctResponses + incorrectResponses + prematureResponses);
vigilanceData.pokePreference = numberRightPokes / (numberRightPokes + numberLeftPokes);
vigilanceData.omissions = omissions;

end