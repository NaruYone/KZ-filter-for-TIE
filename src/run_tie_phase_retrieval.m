% TIE_woMirrorPad_refactored
% Phase retrieval from a through-focus TIFF stack using the transport of
% intensity equation (TIE), without mirror padding.
%
% The script reads one 3-D TIFF stack, reconstructs TIE phase maps at the
% selected focal planes, removes low-frequency cloudy background noise with
% a Kolmogorov-Zurbenko (KZ) moving-average filter, writes diagnostic
% images plus normalized TIFF stacks, and opens an interactive z-stack
% browser.

clearvars
tic

%% User parameters
fprintf('Setting parameters...\n');

inputTiffPath = fullfile('data', 'example', 'example_tie_stack.tif');
outputRoot = 'results';

wavelength = 561e-9;                 % Illumination wavelength [m]
pixelSize = 212.55 / 512 * 1e-6;     % Pixel pitch in the object plane [m]
scaleBarLengthUm = 20;               % Scale-bar length shown in the GUI [um]
sliceOffset = 2;                     % Axial slice offset used for dI/dz
sliceSpacing = 0.61e-6;              % Axial spacing between adjacent slices [m]
defocusDistance = sliceSpacing * sliceOffset;

poissonRegularization = 1e8;         % Regularization term for Poisson solves
intensityFloor = 1e-6;               % Prevents division by zero in dark pixels

smoothingWindowLength = 512;         % Window length for the moving average
kzIterationCount = 2;                % Number of KZ filter iterations

centerSelectionMode = 'all';         % 'all', 'middle', or 'custom'
customCenterSlices = [];             % Used only when centerSelectionMode is 'custom'
writeSliceImages = true;             % Write per-slice BMP/PNG diagnostic images
showDiagnosticFigures = false;       % Display fixed figures for the last processed slice
showStackBrowser = true;             % Display an interactive z-stack browser

%% Load input data
fprintf('Loading input TIFF stack...\n');

[~, inputBaseName, ~] = fileparts(inputTiffPath);
intensityStack = double(tiffreadVolume(inputTiffPath));
intensityStack = intensityStack ./ max(intensityStack(:));

[numRows, numCols, numSlices] = size(intensityStack);

centerSlices = selectCenterSlices( ...
    numSlices, sliceOffset, centerSelectionMode, customCenterSlices);

%% Prepare the Poisson solver denominator
poissonDenominator = makePoissonDenominator( ...
    numRows, numCols, pixelSize, poissonRegularization);

%% TIE phase retrieval
fprintf('Starting TIE phase retrieval...\n');

numCenters = numel(centerSlices);
phaseStack = zeros(numRows, numCols, numCenters);
denoisedPhaseStack = zeros(numRows, numCols, numCenters);
cloudyNoiseStack = zeros(numRows, numCols, numCenters);

for centerIndex = 1:numCenters
    centerSlice = centerSlices(centerIndex);
    fprintf('Processing center slice %d (%d/%d)\n', ...
        centerSlice, centerIndex, numCenters);

    inFocusImage = intensityStack(:, :, centerSlice);
    overFocusImage = intensityStack(:, :, centerSlice - sliceOffset);
    underFocusImage = intensityStack(:, :, centerSlice + sliceOffset);

    phaseWithNoise = retrieveTiePhase( ...
        inFocusImage, overFocusImage, underFocusImage, ...
        wavelength, defocusDistance, pixelSize, ...
        poissonDenominator, intensityFloor);

    phaseStack(:, :, centerIndex) = phaseWithNoise;

    if writeSliceImages
        writeRawPhaseImage( ...
            phaseWithNoise, outputRoot, inputBaseName, centerSlice, sliceOffset);
        writeFocusImages( ...
            inFocusImage, overFocusImage, underFocusImage, ...
            outputRoot, inputBaseName, centerSlice, sliceOffset);
    end

    %% Cloudy-noise removal
    noiseRemovalStart = tic;

    [denoisedPhase, cloudyNoise, phaseLine, denoisedPhaseLine, cloudyNoiseLine] = ...
        removeCloudyNoise(phaseWithNoise, smoothingWindowLength, kzIterationCount);

    fprintf('Cloudy-noise removal time: %.3f seconds\n', toc(noiseRemovalStart));

    denoisedPhaseStack(:, :, centerIndex) = denoisedPhase;
    cloudyNoiseStack(:, :, centerIndex) = cloudyNoise;

    if writeSliceImages
        writeDenoisedPhaseImage( ...
            denoisedPhase, outputRoot, inputBaseName, centerSlice, ...
            sliceOffset, smoothingWindowLength);
        writeCloudyNoiseImage( ...
            cloudyNoise, outputRoot, inputBaseName, centerSlice, ...
            sliceOffset, smoothingWindowLength);
    end
end

fprintf('TIE calculation time: %.3f seconds\n', toc);

%% Save normalized TIFF stacks
writeNormalizedTiffStack( ...
    denoisedPhaseStack, ...
    fullfile(outputRoot, sprintf('%s_PhaseKz_%d_%dwoMP.tif', ...
        inputBaseName, sliceOffset, smoothingWindowLength)), ...
    centerSlices);

writeNormalizedTiffStack( ...
    phaseStack, ...
    fullfile(outputRoot, sprintf('%s_Phase_%d_%dwoMP.tif', ...
        inputBaseName, sliceOffset, smoothingWindowLength)), ...
    centerSlices);

%% Display diagnostic figures
if showStackBrowser
    displayPhaseStackBrowser( ...
        phaseStack, denoisedPhaseStack, cloudyNoiseStack, ...
        intensityStack, centerSlices, sliceOffset, sliceSpacing, ...
        pixelSize, scaleBarLengthUm);
end

if showDiagnosticFigures
    displayNoiseRemovalDiagnostics( ...
        phaseWithNoise, denoisedPhase, cloudyNoise, ...
        phaseLine, denoisedPhaseLine, cloudyNoiseLine);

    displayInputAndPhaseImages( ...
        phaseWithNoise, inFocusImage, overFocusImage, underFocusImage);
end

%% Local functions
function centerSlices = selectCenterSlices( ...
    numSlices, sliceOffset, centerSelectionMode, customCenterSlices)

    validCenterSlices = (sliceOffset + 1):(numSlices - sliceOffset);
    centerSelectionMode = char(centerSelectionMode);

    if isempty(validCenterSlices)
        error('sliceOffset is too large for this z-stack.');
    end

    switch lower(centerSelectionMode)
        case 'all'
            centerSlices = validCenterSlices;

        case 'middle'
            centerSlices = round((numSlices + 1) / 2);

        case 'custom'
            if isempty(customCenterSlices)
                error('customCenterSlices must be specified when centerSelectionMode is ''custom''.');
            end
            centerSlices = customCenterSlices(:).';

        otherwise
            error('centerSelectionMode must be ''all'', ''middle'', or ''custom''.');
    end

    centerSlices = unique(centerSlices, 'stable');
    validateCenterSlices(centerSlices, sliceOffset, numSlices);
end

function validateCenterSlices(centerSlices, sliceOffset, numSlices)
    if any(centerSlices ~= round(centerSlices))
        error('Center slice indices must be integers.');
    end

    if any(centerSlices - sliceOffset < 1) || any(centerSlices + sliceOffset > numSlices)
        error('The selected center slice and sliceOffset exceed the z-stack bounds.');
    end
end

function denominator = makePoissonDenominator(numRows, numCols, pixelSize, regularization)
    xFrequencies = ((0:numCols - 1) - numCols / 2) ./ (numCols * pixelSize);
    yFrequencies = ((0:numRows - 1) - numRows / 2) ./ (numRows * pixelSize);
    [frequencyX, frequencyY] = meshgrid(xFrequencies, yFrequencies);

    denominator = -4 * pi^2 .* (frequencyX.^2 + frequencyY.^2 + regularization);
end

function phase = retrieveTiePhase( ...
    inFocusImage, overFocusImage, underFocusImage, ...
    wavelength, defocusDistance, pixelSize, poissonDenominator, intensityFloor)

    axialIntensityDerivative = ...
        (overFocusImage - underFocusImage) ./ (2 * defocusDistance * wavelength);

    auxiliarySpectrum = fftshift(fft2(axialIntensityDerivative)) ./ poissonDenominator;
    auxiliaryPotential = -2 * pi * ifft2(ifftshift(auxiliarySpectrum));

    [potentialGradientX, potentialGradientY] = ...
        gradient(auxiliaryPotential, pixelSize, pixelSize);

    normalizedGradientX = potentialGradientX ./ (inFocusImage + intensityFloor);
    normalizedGradientY = potentialGradientY ./ (inFocusImage + intensityFloor);

    [divergenceX, ~] = gradient(normalizedGradientX, pixelSize, pixelSize);
    [~, divergenceY] = gradient(normalizedGradientY, pixelSize, pixelSize);

    phaseSource = divergenceX + divergenceY;
    phaseSpectrum = fftshift(fft2(phaseSource)) ./ poissonDenominator;

    phase = real(ifft2(ifftshift(phaseSpectrum)));
end

function [denoisedPhase, cloudyNoise, phaseLine, denoisedPhaseLine, cloudyNoiseLine] = ...
    removeCloudyNoise(phase, smoothingWindowLength, kzIterationCount)

    [numRows, numCols] = size(phase);

    % The transpose preserves the row-major order used in the original script.
    phaseLine = reshape(phase.', 1, []);
    cloudyNoiseLine = phaseLine;

    for iteration = 1:kzIterationCount
        cloudyNoiseLine = movmean(cloudyNoiseLine, smoothingWindowLength);
    end

    denoisedPhaseLine = phaseLine - cloudyNoiseLine;

    denoisedPhase = reshape(denoisedPhaseLine, numCols, numRows).';
    cloudyNoise = reshape(cloudyNoiseLine, numCols, numRows).';
end

function writeRawPhaseImage(phase, outputRoot, inputBaseName, centerSlice, sliceOffset)
    outputFolder = fullfile(outputRoot, inputBaseName, '3D_Phase', ...
        sprintf('stackdiff_%dwoMP', sliceOffset));
    ensureFolderExists(outputFolder);

    outputFile = fullfile(outputFolder, ...
        sprintf('TIEPhase_centerpix=%d_pixdiff=%dwoMP.bmp', centerSlice, sliceOffset));

    imwrite(normalizeToUint8(phase), outputFile);
end

function writeDenoisedPhaseImage( ...
    denoisedPhase, outputRoot, inputBaseName, centerSlice, ...
    sliceOffset, smoothingWindowLength)

    outputFolder = fullfile(outputRoot, inputBaseName, '3D_Phase_wonoise', ...
        sprintf('stackdiff_%d_%dwoMP', sliceOffset, smoothingWindowLength));
    ensureFolderExists(outputFolder);

    outputFile = fullfile(outputFolder, ...
        sprintf('DenoiseTIEPhase_mNum=%d_centerpix=%d_pixdiff=%dwoMP.bmp', ...
            smoothingWindowLength, centerSlice, sliceOffset));

    imwrite(normalizeToUint8(denoisedPhase), outputFile);
end

function writeCloudyNoiseImage( ...
    cloudyNoise, outputRoot, inputBaseName, centerSlice, ...
    sliceOffset, smoothingWindowLength)

    outputFolder = fullfile(outputRoot, inputBaseName, 'Cloudynoise', ...
        sprintf('stackdiff_%d_%dwoMP', sliceOffset, smoothingWindowLength));
    ensureFolderExists(outputFolder);

    outputFile = fullfile(outputFolder, ...
        sprintf('CloudyNoise_mNum=%d_centerpix=%d_pixdiff=%dwoMP.bmp', ...
            smoothingWindowLength, centerSlice, sliceOffset));

    imwrite(normalizeToUint8(cloudyNoise), outputFile);
end

function writeFocusImages( ...
    inFocusImage, overFocusImage, underFocusImage, ...
    outputRoot, inputBaseName, centerSlice, sliceOffset)

    outputFolder = fullfile(outputRoot, inputBaseName, 'Intensity', ...
        sprintf('stackdiff_%dwoMP', sliceOffset));
    ensureFolderExists(outputFolder);

    imwrite(normalizeByMaxToUint8(inFocusImage), ...
        fullfile(outputFolder, sprintf('I_in_centerpix=%dwoMP.png', centerSlice)));
    imwrite(normalizeByMaxToUint8(overFocusImage), ...
        fullfile(outputFolder, sprintf('I_over_centerpix=%dwoMP.png', centerSlice)));
    imwrite(normalizeByMaxToUint8(underFocusImage), ...
        fullfile(outputFolder, sprintf('I_under_centerpix=%dwoMP.png', centerSlice)));
end

function writeNormalizedTiffStack(phaseStack, outputFile, centerSlices)
    ensureFolderExists(fileparts(outputFile));

    normalizedStack = normalizeToUnitInterval(phaseStack);
    minValue = min(phaseStack(:));
    maxValue = max(phaseStack(:));
    description = sprintf('\nmax=%.6frad\nmin=%.6frad\ncenterSlices=%s', ...
        maxValue, minValue, formatCenterSlices(centerSlices));

    if exist(outputFile, 'file')
        delete(outputFile);
    end

    for sliceIndex = 1:size(normalizedStack, 3)
        slice = normalizedStack(:, :, sliceIndex);

        if sliceIndex == 1
            imwrite(slice, outputFile, 'tif', ...
                'Compression', 'none', ...
                'Description', description);
        else
            imwrite(slice, outputFile, 'tif', ...
                'WriteMode', 'append', ...
                'Compression', 'none', ...
                'Description', description);
        end
    end
end

function centerSliceText = formatCenterSlices(centerSlices)
    if numel(centerSlices) > 1 && all(diff(centerSlices) == 1)
        centerSliceText = sprintf('%d:%d', centerSlices(1), centerSlices(end));
    else
        centerSliceText = mat2str(centerSlices);
    end
end

function imageUint8 = normalizeToUint8(image)
    imageUint8 = uint8(255 * normalizeToUnitInterval(image));
end

function normalizedImage = normalizeToUnitInterval(image)
    minValue = min(image(:));
    maxValue = max(image(:));

    if maxValue == minValue
        normalizedImage = zeros(size(image));
    else
        normalizedImage = (image - minValue) ./ (maxValue - minValue);
    end
end

function imageUint8 = normalizeByMaxToUint8(image)
    maxValue = max(image(:));

    if maxValue == 0
        imageUint8 = zeros(size(image), 'uint8');
    else
        imageUint8 = uint8(255 * image ./ maxValue);
    end
end

function ensureFolderExists(folderPath)
    if ~exist(folderPath, 'dir')
        mkdir(folderPath);
    end
end

function displayPhaseStackBrowser( ...
    phaseStack, denoisedPhaseStack, cloudyNoiseStack, ...
    intensityStack, centerSlices, sliceOffset, sliceSpacing, ...
    pixelSize, scaleBarLengthUm)

    numCenters = numel(centerSlices);
    numInputSlices = size(intensityStack, 3);
    imageSize = size(phaseStack(:, :, 1));
    middleSlice = (numInputSlices + 1) / 2;

    phaseLimits = getDisplayLimits(phaseStack);
    denoisedPhaseLimits = getDisplayLimits(denoisedPhaseStack);
    cloudyNoiseLimits = getDisplayLimits(cloudyNoiseStack);

    browserFigure = figure( ...
        'Name', 'TIE phase z-stack browser', ...
        'Position', [100, 100, 1500, 850]);

    plotPanel = uipanel(browserFigure, ...
        'Units', 'normalized', ...
        'Position', [0.04, 0.12, 0.92, 0.82], ...
        'BorderType', 'none');

    browserLayout = tiledlayout(plotPanel, 2, 3, ...
        'Padding', 'compact', ...
        'TileSpacing', 'compact');

    browserTitle = title(browserLayout, '');

    phaseAxes = nexttile(browserLayout);
    phaseImage = imagesc(phaseAxes, phaseStack(:, :, 1));
    configureImageAxes(phaseAxes, phaseLimits, 'Phase w/ noise');
    addScaleBar(phaseAxes, imageSize, pixelSize, scaleBarLengthUm, true);

    denoisedAxes = nexttile(browserLayout);
    denoisedImage = imagesc(denoisedAxes, denoisedPhaseStack(:, :, 1));
    configureImageAxes(denoisedAxes, denoisedPhaseLimits, 'Phase w/o noise');
    addScaleBar(denoisedAxes, imageSize, pixelSize, scaleBarLengthUm, false);

    noiseAxes = nexttile(browserLayout);
    noiseImage = imagesc(noiseAxes, cloudyNoiseStack(:, :, 1));
    configureImageAxes(noiseAxes, cloudyNoiseLimits, 'Cloudy noise');
    addScaleBar(noiseAxes, imageSize, pixelSize, scaleBarLengthUm, false);

    inFocusAxes = nexttile(browserLayout);
    inFocusImage = imagesc(inFocusAxes, intensityStack(:, :, centerSlices(1)));
    configureImageAxes(inFocusAxes, [0, 1], 'In focus');
    addScaleBar(inFocusAxes, imageSize, pixelSize, scaleBarLengthUm, false);

    overFocusAxes = nexttile(browserLayout);
    overFocusImage = imagesc(overFocusAxes, intensityStack(:, :, centerSlices(1) - sliceOffset));
    configureImageAxes(overFocusAxes, [0, 1], 'Over focus');
    addScaleBar(overFocusAxes, imageSize, pixelSize, scaleBarLengthUm, false);

    underFocusAxes = nexttile(browserLayout);
    underFocusImage = imagesc(underFocusAxes, intensityStack(:, :, centerSlices(1) + sliceOffset));
    configureImageAxes(underFocusAxes, [0, 1], 'Under focus');
    addScaleBar(underFocusAxes, imageSize, pixelSize, scaleBarLengthUm, false);

    if numCenters > 1
        sliderStep = [1 / (numCenters - 1), min(10 / (numCenters - 1), 1)];
        sliderEnable = 'on';
        sliderMax = numCenters;
    else
        sliderStep = [1, 1];
        sliderEnable = 'off';
        sliderMax = 2;
    end

    sliceSlider = uicontrol(browserFigure, ...
        'Style', 'slider', ...
        'Units', 'normalized', ...
        'Position', [0.14, 0.045, 0.68, 0.035], ...
        'Min', 1, ...
        'Max', sliderMax, ...
        'Value', 1, ...
        'SliderStep', sliderStep, ...
        'Enable', sliderEnable, ...
        'Callback', @updateBrowserDisplay);

    uicontrol(browserFigure, ...
        'Style', 'text', ...
        'Units', 'normalized', ...
        'Position', [0.05, 0.042, 0.08, 0.035], ...
        'String', 'z slice', ...
        'HorizontalAlignment', 'right');

    sliceText = uicontrol(browserFigure, ...
        'Style', 'text', ...
        'Units', 'normalized', ...
        'Position', [0.83, 0.042, 0.14, 0.035], ...
        'String', '', ...
        'HorizontalAlignment', 'left');

    updateBrowserDisplay(sliceSlider, []);

    function updateBrowserDisplay(source, ~)
        stackIndex = round(source.Value);
        stackIndex = max(1, min(numCenters, stackIndex));
        source.Value = stackIndex;

        centerSlice = centerSlices(stackIndex);
        overSlice = centerSlice - sliceOffset;
        underSlice = centerSlice + sliceOffset;
        relativeZ = (centerSlice - middleSlice) * sliceSpacing * 1e6;

        phaseImage.CData = phaseStack(:, :, stackIndex);
        denoisedImage.CData = denoisedPhaseStack(:, :, stackIndex);
        noiseImage.CData = cloudyNoiseStack(:, :, stackIndex);
        inFocusImage.CData = intensityStack(:, :, centerSlice);
        overFocusImage.CData = intensityStack(:, :, overSlice);
        underFocusImage.CData = intensityStack(:, :, underSlice);

        browserTitle.String = sprintf( ...
            'Center slice %d/%d: z index = %d, relative z = %.3f um', ...
            stackIndex, numCenters, centerSlice, relativeZ);
        sliceText.String = sprintf('%d / %d', stackIndex, numCenters);

        title(inFocusAxes, sprintf('In focus (z = %d)', centerSlice));
        title(overFocusAxes, sprintf('Over focus (z = %d)', overSlice));
        title(underFocusAxes, sprintf('Under focus (z = %d)', underSlice));
    end
end

function configureImageAxes(axesHandle, displayLimits, titleText)
    axis(axesHandle, 'image');
    axesHandle.CLim = displayLimits;
    colormap(axesHandle, 'gray');
    colorbar(axesHandle);
    title(axesHandle, titleText);
end

function addScaleBar(axesHandle, imageSize, pixelSize, scaleBarLengthUm, showLabel)
    numRows = imageSize(1);
    numCols = imageSize(2);

    requestedBarLengthPixels = scaleBarLengthUm * 1e-6 / pixelSize;
    maxBarLengthPixels = max(1, round(numCols * 0.35));
    barLengthPixels = max(1, min(round(requestedBarLengthPixels), maxBarLengthPixels));
    displayedScaleBarLengthUm = barLengthPixels * pixelSize * 1e6;

    marginPixels = max(8, round(0.04 * min(numRows, numCols)));
    barXEnd = numCols - marginPixels;
    barXStart = barXEnd - barLengthPixels;
    barY = numRows - marginPixels;
    labelY = barY - marginPixels * 0.35;

    hold(axesHandle, 'on');
    plot(axesHandle, [barXStart, barXEnd], [barY, barY], ...
        'Color', 'w', ...
        'LineWidth', 4);

    if showLabel
        text(axesHandle, mean([barXStart, barXEnd]), labelY, ...
            sprintf('%.0f um', displayedScaleBarLengthUm), ...
            'Color', 'w', ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom');
    end

    hold(axesHandle, 'off');
end

function displayLimits = getDisplayLimits(imageStack)
    minValue = min(imageStack(:));
    maxValue = max(imageStack(:));

    if maxValue == minValue
        displayLimits = [minValue - 0.5, maxValue + 0.5];
    else
        displayLimits = [minValue, maxValue];
    end
end

function displayNoiseRemovalDiagnostics( ...
    phaseWithNoise, denoisedPhase, cloudyNoise, ...
    phaseLine, denoisedPhaseLine, cloudyNoiseLine)

    [numRows, numCols] = size(phaseWithNoise);
    plotAxis = linspace(0, 1, numRows * numCols);

    noisyPhaseMin = min(phaseLine(:));
    noisyPhaseMax = max(phaseLine(:));
    phaseMargin = 0.1;

    figure('Position', [100, 100, 1500, 800]);

    subplot(2, 3, 1);
    colormap('gray');
    imagesc(phaseWithNoise);
    colorbar;
    axis image;
    title('Phase w/ noise');

    subplot(2, 3, 2);
    colormap('gray');
    imagesc(denoisedPhase);
    colorbar;
    axis image;
    title('Phase w/o noise');

    subplot(2, 3, 3);
    colormap('gray');
    imagesc(cloudyNoise);
    colorbar;
    axis image;
    title('Cloudy noise');

    subplot(2, 3, 4);
    plot(plotAxis, phaseLine, 'b', 'LineWidth', 2);
    title('1D phase w/ noise');
    xlabel('x');
    ylabel('Phase');
    grid on;
    ylim([noisyPhaseMin - phaseMargin, noisyPhaseMax + phaseMargin]);

    subplot(2, 3, 5);
    plot(plotAxis, denoisedPhaseLine, 'b', 'LineWidth', 2);
    title('1D phase w/o noise');
    xlabel('x');
    ylabel('Phase');
    grid on;
    ylim([noisyPhaseMin - phaseMargin, noisyPhaseMax + phaseMargin]);

    subplot(2, 3, 6);
    plot(plotAxis, cloudyNoiseLine, 'b', 'LineWidth', 2);
    title('1D cloudy noise');
    xlabel('x');
    ylabel('Phase');
    grid on;
    ylim([noisyPhaseMin - phaseMargin, noisyPhaseMax + phaseMargin]);
end

function displayInputAndPhaseImages( ...
    phaseWithNoise, inFocusImage, overFocusImage, underFocusImage)

    figure('Position', [100, 100, 800, 800]);

    subplot(2, 2, 1);
    colormap('gray');
    imagesc(phaseWithNoise);
    colorbar;
    axis image;
    title('Phase distribution');

    subplot(2, 2, 2);
    colormap('gray');
    imshow(inFocusImage);
    colorbar;
    axis image;
    title('In focus');

    subplot(2, 2, 3);
    colormap('gray');
    imshow(overFocusImage);
    colorbar;
    axis image;
    title('Over focus');

    subplot(2, 2, 4);
    colormap('gray');
    imshow(underFocusImage);
    colorbar;
    axis image;
    title('Under focus');
end
