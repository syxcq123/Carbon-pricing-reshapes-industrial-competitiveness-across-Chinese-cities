% RUN_SENSITIVITY_ANALYSIS  Test sensitivity to substitution elasticities.
%   At 500 RMB/t CO2, compare baseline elasticities with values 30 percent
%   lower and higher. Use a separate zero-price run to measure changes in
%   output and emissions for each of the 313 MRIO regions.
%
%   Export regional outcomes and correlations across elasticity cases.
%   The correlation step uses corr from Statistics and Machine Learning Toolbox.
%   See also SIMULATE_WITH_CUSTOM_ELASTICITIES.

clear; clc;

%% 1. Load the 2017 MRIO table and direct CO2 emissions
load('China city MRIO_2017.mat');
% Each row contains 42 sectors for one region. Stack sectors within regions.
CO2 = xlsread('data_input.xlsx','CO2_2017');
CO2_2 = reshape(CO2', [42*313,1]);

F_17  = MRIO.F;
Z_17  = MRIO.Z;
EX_17 = MRIO.Export;
VA_17 = MRIO.VA(5,1:13146)';

X_17 = sum(F_17,2) + sum(Z_17,2) + EX_17;

% Form the technical coefficients and the baseline Leontief inverse.
A_17 = Z_17 ./ X_17';
A_17(isnan(A_17)) = 0;
A_17(isinf(A_17)) = 0;
L_17 = inv(eye(size(A_17)) - A_17);

va_ratio = VA_17 ./ X_17;
va_ratio(isnan(va_ratio)) = 0;
va_ratio(isinf(va_ratio)) = 0;

intensity_base = CO2_2 ./ X_17;
intensity_base(isnan(intensity_base)) = 0;
intensity_base(isinf(intensity_base)) = 0;

%% 2. Convert intensity reductions to multipliers
% Read percentage reductions for 150, 200, 300 and 500 RMB/t CO2 in order.
[~, ~, raw] = xlsread('intensity change2.xlsx');
intensity_percent = cell2mat(raw(2:end,2:5));
intensity_ratio = 1 - intensity_percent / 100;
% Prepend a multiplier of one for the zero-price baseline.
intensity_ratio = [ones(42,1), intensity_ratio];

%% 3. Select the 500 RMB/t CO2 case and apply the sector multipliers
% The 42 rows follow MRIO sector order. Columns follow carbon_price_list.
Final_change = xlsread("F_change_by_carbonprice.xlsx");

carbon_price_list = [0, 150, 200, 300, 500];
target_cp = 500;
s = find(carbon_price_list == target_cp);
carbon_price = carbon_price_list(s);

% Apply the same sector multipliers to all regions before trade reallocation.
intensity_adjusted = intensity_base .* repmat(intensity_ratio(:,s), 313, 1);
F_adjusted = F_17 .* repmat(Final_change(:,s), 313, size(F_17,2));

%% 4. Define baseline, low and high substitution elasticities
% Each entry is the baseline elasticity of one MRIO sector in S1 to S42 order.
sigma_base = [
    1.5
    2
    2
    2
    2
    1.5
    1.5
    2
    2
    2
    2
    2
    2
    2
    2
    2
    2
    2.5
    2.5
    2.5
    2.5
    2.5
    2.5
    2.5
    1.5
    1.5
    1.5
    1.5
    1.5
    1.5
    1.5
    2
    1.5
    1.5
    1.5
    1.5
    1.5
    1.5
    1.5
    1.5
    2
    1.5
];

sigma_low  = sigma_base * 0.7;
sigma_high = sigma_base * 1.3;

sigma_names = {'baseline','low','high'};
sigma_list = {sigma_base, sigma_low, sigma_high};

%% 5. Calculate the zero-price reference using baseline elasticities
[X0, CO20, E0, ~, ~, ~, ~, ~] = simulate_with_custom_elasticities( ...
    0, intensity_base, F_17, Z_17, L_17, EX_17, sigma_base);

X0_city = sum(reshape(X0, [42,313])', 2);
CO20_city = sum(reshape(CO20, [42,313])', 2);

%% 6. Evaluate all three elasticity cases at the target price
result_table = table();

for k = 1:length(sigma_list)
    sigma_current = sigma_list{k};
    scenario_name = sigma_names{k};

    fprintf('Simulating the %s elasticity case at %d RMB/t CO2.\n', scenario_name, carbon_price);

    [Xk, CO2k, Ek, Pk, F2k, Zk, CFk, price_ratiok] = simulate_with_custom_elasticities( ...
        carbon_price, intensity_adjusted, F_adjusted, Z_17, L_17, EX_17, sigma_current);

    % Compute output changes in percent and reductions in Mt CO2.
    X_city = sum(reshape(Xk, [42,313])', 2);
    CO2_city = sum(reshape(CO2k, [42,313])', 2);

    OutputChangePct = (X_city - X0_city) ./ X0_city * 100;
    CO2Reduction = CO20_city - CO2_city;

    % Use the baseline Leontief inverse to calculate carbon costs.
    % The factor 100 converts Mt CO2 times RMB/t CO2 to units of 10,000 RMB.
    CO2_complete = L_17 * CO2k;
    delta_C = carbon_price * CO2_complete * 100;

    delta_C_matrix = reshape(delta_C, [42,313])';

    VA_new = va_ratio .* Xk;
    VA_new_matrix = reshape(VA_new, [42,313])';

    CVA_matrix = delta_C_matrix ./ VA_new_matrix;
    CVA_matrix(isnan(CVA_matrix)) = 0;
    CVA_matrix(isinf(CVA_matrix)) = 0;

    % Weight sectoral CVA ratios by scenario value added within each region.
    CVA_city = zeros(313,1);
    for i = 1:313
        weights = VA_new_matrix(i,:);
        values = CVA_matrix(i,:);
        CVA_city(i) = sum(values .* weights) / (sum(weights) + eps);
    end

    % Export one value per MRIO region for each outcome.
    writematrix(OutputChangePct, sprintf('sensitivity_output_change_%s_CP_%d.csv', scenario_name, carbon_price));
    writematrix(CO2Reduction, sprintf('sensitivity_CO2_reduction_%s_CP_%d.csv', scenario_name, carbon_price));
    writematrix(CVA_city, sprintf('sensitivity_CVA_city_%s_CP_%d.csv', scenario_name, carbon_price));

    % CityID covers 309 cities and four province-level regions.
    T = table( ...
        repmat(string(scenario_name),313,1), ...
        repmat(carbon_price,313,1), ...
        (1:313)', ...
        X_city, ...
        OutputChangePct, ...
        CO2_city, ...
        CO2Reduction, ...
        CVA_city, ...
        'VariableNames', { ...
        'ElasticityScenario','CarbonPrice','CityID', ...
        'Output','OutputChangePct','CO2','CO2Reduction','CVA'} ...
    );

    result_table = [result_table; T];
end

writetable(result_table, sprintf('sensitivity_city_results_CP_%d.csv', carbon_price));

%% 7. Compare the low and high cases with baseline elasticities
% Calculate Pearson correlations across the 313 regions at the same price.
T = result_table;

T_base = T(T.ElasticityScenario == "baseline", :);
T_low  = T(T.ElasticityScenario == "low", :);
T_high = T(T.ElasticityScenario == "high", :);

corr_output_low  = corr(T_base.OutputChangePct, T_low.OutputChangePct, 'Rows','complete');
corr_output_high = corr(T_base.OutputChangePct, T_high.OutputChangePct, 'Rows','complete');

corr_cva_low  = corr(T_base.CVA, T_low.CVA, 'Rows','complete');
corr_cva_high = corr(T_base.CVA, T_high.CVA, 'Rows','complete');

corr_co2_low  = corr(T_base.CO2Reduction, T_low.CO2Reduction, 'Rows','complete');
corr_co2_high = corr(T_base.CO2Reduction, T_high.CO2Reduction, 'Rows','complete');

corr_table = table( ...
    ["low";"high"], ...
    [corr_output_low; corr_output_high], ...
    [corr_cva_low; corr_cva_high], ...
    [corr_co2_low; corr_co2_high], ...
    'VariableNames', {'ElasticityScenario','Corr_OutputChange','Corr_CVA','Corr_CO2Reduction'} ...
);

writetable(corr_table, sprintf('sensitivity_correlation_CP_%d.csv', carbon_price));

disp('Elasticity sensitivity analysis complete.');
disp(corr_table);
