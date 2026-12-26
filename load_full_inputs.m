function m = load_full_inputs()
% LOAD_FULL_INPUTS  Read and validate one complete set of model inputs.
%   Set FULL_INPUT_DIR to the folder with the MRIO file and three workbooks,
%   or run from that folder with these scripts on the MATLAB path.
%   All outputs go to the full_results subfolder beside this file.

    root = getenv('FULL_INPUT_DIR');
    if isempty(root)
        root = pwd;
    end
    source = fullfile(root, 'China city MRIO_2017.mat');
    emissions = fullfile(root, 'data_input.xlsx');
    demand = fullfile(root, 'F_change_by_carbonprice.xlsx');
    intensity = fullfile(root, 'intensity change2.xlsx');
    for f = {source, emissions, demand, intensity}
        assert(isfile(f{1}), 'Missing input file: %s. Check FULL_INPUT_DIR.', f{1});
    end

    m.prices = [0, 150, 200, 300, 500];
    sectorID = "S" + string((1:42)');
    D = readcell(demand, 'Sheet', 'Sheet1', 'Range', 'A1:G43');
    I = readcell(intensity, 'Sheet', 'Sheet1', 'Range', 'A1:E43');
    assert(isequal(strip(string(D(2:end,1))), sectorID) && ...
           isequal(strip(string(I(2:end,1))), sectorID), ...
           'Both parameter tables must list S1 to S42 in MRIO order.');
    assert(isequal(strip(string(I(1,2:5))), "PC_" + string(m.prices(2:end))), ...
           'Check the 150, 200, 300 and 500 intensity columns.');

    % Keep the supplied multipliers unchanged. The second demand column is
    % the low-price assumption used at 150, including in the legacy workbook.
    header = strip(string(D(1,3:7)));
    expected = string(m.prices) + "RMB";
    if isequal(header, ["0RMB","100RMB","200RMB","300RMB","500RMB"])
        warning('FullModel:LowPriceAssumption', ...
            'Using the unmodified legacy 100RMB column as the 150 RMB/t assumption.');
    else
        assert(isequal(header, expected), 'Unexpected demand column order.');
    end
    m.Final_change = cell2mat(D(2:43,3:7));
    pct = cell2mat(I(2:43,2:5));
    validateattributes(m.Final_change, {'numeric'}, {'size',[42,5],'real','finite','nonnegative'});
    validateattributes(pct, {'numeric'}, {'size',[42,4],'real','finite','>=',0,'<=',100});
    assert(all(m.Final_change(:,1) == 1), 'Zero-price demand must equal baseline demand.');
    m.intensity_ratio = [ones(42,1), 1 - pct/100];

    % Retain all 313 regions for the model. Only the reporting sample drops
    % Hainan, Yunnan, Tibet and Qinghai, in that order.
    regions = readcell(emissions, 'Sheet', 'CO2_2017', 'Range', 'A2:B314');
    sectorNames = readcell(emissions, 'Sheet', 'CO2_2017', 'Range', 'C1:AR1');
    assert(isequal(strip(string(sectorNames(:))), strip(string(D(2:end,2)))), ...
           'The emissions and demand tables use different sector orders.');
    provinceRows = [235, 267, 268, 293];
    place = strip(string(regions));
    assert(numel(unique(place(:,2))) == 313 && ...
           all(place(provinceRows,1) == place(provinceRows,2)), ...
           'Check the 313-region order and the four province-level entries.');
    m.city_rows = setdiff((1:313)', provinceRows);
    CO2 = readmatrix(emissions, 'Sheet', 'CO2_2017', 'Range', 'C2:AR314');
    validateattributes(CO2, {'numeric'}, {'size',[313,42],'real','finite'});

    sourceData = load(source, 'MRIO');
    m.F = sourceData.MRIO.F;
    m.Z = sourceData.MRIO.Z;
    m.EX = sourceData.MRIO.Export(:);
    VA = sourceData.MRIO.VA(5,1:13146)';
    assert(isequal(size(m.F), [13146,1565]) && isequal(size(m.Z), [13146,13146]) ...
           && numel(m.EX) == 13146, 'Expected 313 regions, 42 sectors and five demand categories.');
    X = sum(m.F,2) + sum(m.Z,2) + m.EX;

    % In the original model, a zero-output cell has zero intensity and VA share.
    m.intensity_base = reshape(CO2', [], 1) ./ X;
    m.intensity_base(~isfinite(m.intensity_base)) = 0;
    m.va_ratio = VA ./ X;
    m.va_ratio(~isfinite(m.va_ratio)) = 0;
    A = m.Z ./ X';
    A(~isfinite(A)) = 0;
    m.L = inv(eye(size(A)) - A);

    m.out = fullfile(fileparts(mfilename('fullpath')), 'full_results');
    if ~isfolder(m.out)
        mkdir(m.out);
    end
    fprintf('Input directory: %s\nFull results: %s\n', root, m.out);
end
