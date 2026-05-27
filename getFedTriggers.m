% Programmer: BA Toth

% Date: Augst 2021

% Purpose: function to isolate discrete events from vigilance task

function [idx, fedTriggers] = getFedTriggers(fedData, timeStamps, photoDFF, cutTime, Fs)

idx = struct;
fedTriggers = struct;

for i = 1:length(fedData.datetimeSync)
    if fedData.datetimeSync(i) > length(timeStamps)
        fedData.datetimeSync = fedData.datetimeSync(1:i - 1);
        fedData.event = fedData.event(1:i - 1);
        break;
    end
end

for i = 1:length(fedData.event)
    if fedData.datetimeSync(i) + cutTime > length(timeStamps)
        fedData.datetimeSync = fedData.datetimeSync(1:i - 1);
        fedData.event = fedData.event(1:i - 1);
        break;
    end
end

if fedData.event(end) == "Pellet"
    fedData.event = fedData.event(1:end - 1);
end

% pull out identifiers
pelletTimes = fedData.datetimeSync(fedData.event == "Pellet");

pelletDropTimes = fedData.datetimeSync(fedData.event == "Pellet") ...
    - fedData.retrieval(fedData.event == "Pellet") * Fs;
pelletDropTimes(isnan(pelletDropTimes)) = [];

for i = 1:length(fedData.event)
    if fedData.event(i) == "Pellet"
        correctTone(i, :) = fedData.datetimeSync(i - 3, :);
        correctLight(i, :) = fedData.datetimeSync(i - 2, :);
        correctPoke(i, :) = fedData.datetimeSync(i - 1, :);
        prevCorrectTone(i, :) = fedData.datetimeSync(i + 1, :);
    end
    
    if (fedData.event(i) == "Right" && fedData.event(i - 1) == "Left light") ...
            || (fedData.event(i) == "Left" && fedData.event(i - 1) == "Right light")
        incorrectTone(i, :) = fedData.datetimeSync(i - 2, :);
        incorrectLight(i, :) = fedData.datetimeSync(i - 1, :);
        incorrectPoke(i, :) = fedData.datetimeSync(i, :);
    end
    
    if fedData.event(i) == "Tone" && i + 1 == length(fedData.event) ...
            || fedData.event(i) == "Tone" && i == length(fedData.event)
    elseif fedData.event(i) == "Tone" && contains(fedData.event(i + 1), "light") ...
            && fedData.event(i + 2) == "Tone"
        omittedTone(i, :) = fedData.datetimeSync(i, :);
        omittedLight(i, :) = fedData.datetimeSync(i + 1, :);
        prevOmittedTone(i, :) = fedData.datetimeSync(i + 2, :);
    end
    
    if fedData.event(i) == "Tone" && i + 1 == length(fedData.event) ...
            || fedData.event(i) == "Tone" && i == length(fedData.event)
    elseif fedData.event(i) == "Tone" && fedData.event(i + 1) == "Right" ...
            || fedData.event(i) == "Tone" && fedData.event(i + 1) == "Left"
        prematureTone(i, :) = fedData.datetimeSync(i, :);
        prematurePoke(i, :) = fedData.datetimeSync(i + 1, :);
    end
end

% remove zeros from arrays
correctTone = nonzeros(correctTone);
correctLight = nonzeros(correctLight);
correctPoke = nonzeros(correctPoke);
prevCorrectTone = nonzeros(prevCorrectTone);

% cut up around different events
for i = 1:length(correctTone)
    fedTriggers.triggerCorrectTone(i, :) = photoDFF(floor((correctTone(i) ...
        - cutTime:correctTone(i) + cutTime)));
    
    fedTriggers.triggerCorrectLight(i, :) = photoDFF(floor((correctLight(i) ...
        - cutTime:correctLight(i) + cutTime)));
    
    fedTriggers.triggerCorrectPoke(i, :) = photoDFF(floor((correctPoke(i) ...
        - cutTime:correctPoke(i) + cutTime)));
    
    fedTriggers.triggerPellet(i, :) = photoDFF(floor((pelletTimes(i) ...
        - cutTime:pelletTimes(i) + cutTime)));
    
    fedTriggers.triggerPrevCorrectTone(i, :) = photoDFF(floor((prevCorrectTone(i) ...
        - cutTime:prevCorrectTone(i) + cutTime)));
end

for i = 1:length(pelletDropTimes) % edge case for nans
    fedTriggers.triggerPelletDrop(i, :) = photoDFF(floor((pelletDropTimes(i) ...
        - cutTime:pelletDropTimes(i) + cutTime)));
end

% we won't always have a premature or an incorrect response, so at the very end,
% we'll check to see if any premature responses happened and if so, we'll get the
% triggers for them. Otherwise, this portion of code won't run

if exist('omittedTone', 'var')
    omittedTone = nonzeros(omittedTone);
    omittedLight = nonzeros(omittedLight);
    prevOmittedTone = nonzeros(prevOmittedTone);
    
    for i = 1:length(omittedTone)
        fedTriggers.triggerOmittedTone(i, :) = photoDFF(floor((omittedTone(i) ...
            - cutTime:omittedTone(i)+ cutTime)));
        
        fedTriggers.triggerOmittedLight(i, :) = photoDFF(floor((omittedLight(i) ...
            - cutTime:omittedLight(i)+ cutTime)));
        
        fedTriggers.triggerPrevOmittedTone(i, :) = photoDFF(floor((prevOmittedTone(i) ...
            - cutTime:prevOmittedTone(i)+ cutTime)));
    end
end

if exist('incorrectTone', 'var')
    incorrectTone = nonzeros(incorrectTone);
    incorrectLight = nonzeros(incorrectLight);
    incorrectPoke = nonzeros(incorrectPoke);
    
    for i = 1:length(incorrectTone)
        fedTriggers.triggerIncorrectTone(i, :) = photoDFF(floor((incorrectTone(i) ...
            - cutTime:incorrectTone(i) + cutTime)));
    
        fedTriggers.triggerIncorrectLight(i, :) = photoDFF(floor((incorrectLight(i) ...
            - cutTime:incorrectLight(i) + cutTime)));
    
        fedTriggers.triggerIncorrectPoke(i, :) = photoDFF(floor((incorrectPoke(i) ...
            - cutTime:incorrectPoke(i) + cutTime)));
    end
end

if exist('prematureTone', 'var')
    prematureTone = nonzeros(prematureTone);
    prematurePoke = nonzeros(prematurePoke);
    
    for i = 1:length(prematureTone)
        fedTriggers.triggerPrematureTone(i, :) = photoDFF(floor((prematureTone(i) ...
            - cutTime:prematureTone(i) + cutTime)));
    
        fedTriggers.triggerPrematurePoke(i, :) = photoDFF(floor((prematurePoke(i) ...
            - cutTime:prematurePoke(i) + cutTime)));
    end
end

% save indices
idx.pellet_drop     = pelletDropTimes;
idx.pellet_ret      = pelletTimes;
idx.correct_tone    = correctTone;
idx.correct_light   = correctLight;
idx.correct_poke    = correctPoke;

if exist('omittedLight', 'var')
    idx.omitted_tone    = omittedTone;
    idx.omitted_light   = omittedLight;
else
    idx.omitted_tone    = [];
    idx.omitted_light   = [];
end

if exist('incorrectPoke', 'var')
    idx.incorrect_tone  = incorrectTone;
    idx.incorrect_light = incorrectLight;
    idx.incorrect_poke  = incorrectPoke;
else
    idx.incorrect_tone  = [];
    idx.incorrect_light = [];
    idx.incorrect_poke  = [];
end

if exist('prematurePoke', 'var')
    idx.premature_tone  = prematureTone;
    idx.premature_poke  = prematurePoke;
else
    idx.premature_tone  = [];
    idx.premature_poke  = [];
end

end