% RUN_SENSITIVITY_ANALYSIS  Test sensitivity to substitution elasticities.
%   At 500 RMB/t CO2, compare baseline elasticities with values 30 percent
%   lower and higher. Use a separate zero-price run to measure changes in
%   output and emissions for each of the 313 MRIO regions.
%
%   Export regional outcomes and correlations across elasticity cases.
%   Pearson correlations use the built-in MATLAB corrcoef function.
%   See also SIMULATE_WITH_CUSTOM_ELASTICITIES.

clear; clc;

%% 1. Use the same Full inputs and price mapping as the main simulation
m = load_full_inputs();
target_cp = 500;
s = find(m.prices == target_cp);
carbon_price = m.prices(s);

% Apply the same sector multipliers to all regions before trade reallocation.
intensity_adjusted = m.intensity_base .* repmat(m.intensity_ratio(:,s), 313, 1);
F_adjusted = m.F .* repmat(m.Final_change(:,s), 313, size(m.F,2));

%% 2. Define baseline, low and high substitution elasticities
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

%% 3. Calculate the zero-price reference using baseline elasticities
[X0, CO20] = simulate_with_custom_elasticities( ...
    0, m.intensity_base, m.F, m.Z, m.L, m.EX, sigma_base);

X0_city = sum(reshape(X0, [42,313])', 2);
CO20_city = sum(reshape(CO20, [42,313])', 2);

%% 4. Evaluate all three elasticity cases at the target price
case_tables = cell(numel(sigma_list),1);

for k = 1:length(sigma_list)
    sigma_current = sigma_list{k};
    scenario_name = sigma_names{k};

    fprintf('Simulating the %s elasticity case at %d RMB/t CO2.\n', scenario_name, carbon_price);

    [Xk, CO2k] = simulate_with_custom_elasticities( ...
        carbon_price, intensity_adjusted, F_adjusted, m.Z, m.L, m.EX, sigma_current);

    % Compute output changes in percent and reductions in Mt CO2.
    X_city = sum(reshape(Xk, [42,313])', 2);
    CO2_city = sum(reshape(CO2k, [42,313])', 2);

    OutputChangePct = (X_city - X0_city) ./ X0_city * 100;
    CO2Reduction = CO20_city - CO2_city;

    % Use the baseline Leontief inverse to calculate carbon costs.
    % The factor 100 converts Mt CO2 times RMB/t CO2 to units of 10,000 RMB.
    CO2_complete = m.L * CO2k;
    delta_C = carbon_price * CO2_complete * 100;

    delta_C_matrix = reshape(delta_C, [42,313])';

    VA_new = m.va_ratio .* Xk;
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
    writematrix(OutputChangePct, fullfile(m.out, sprintf('sensitivity_output_change_%s_CP_%d.csv', scenario_name, carbon_price)));
    writematrix(CO2Reduction, fullfile(m.out, sprintf('sensitivity_CO2_reduction_%s_CP_%d.csv', scenario_name, carbon_price)));
    writematrix(CVA_city, fullfile(m.out, sprintf('sensitivity_CVA_city_%s_CP_%d.csv', scenario_name, carbon_price)));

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

    case_tables{k} = T;
end

%% 5. Keep regional results and also report the 309-city sample for Figure S1
result_table = vertcat(case_tables{:});
writetable(result_table, fullfile(m.out, sprintf('sensitivity_city_results_CP_%d.csv', target_cp)));
[keep, compact_id] = ismember(result_table.CityID, m.city_rows);
cities = result_table(keep,:);
cities.CityID = compact_id(keep);
writetable(cities, fullfile(m.out, sprintf('sensitivity_city_results_309_CP_%d.csv', target_cp)));

regional_r = correlations(result_table);
city_r = correlations(cities);
writetable(regional_r, fullfile(m.out, sprintf('sensitivity_correlation_CP_%d.csv', target_cp)));
writetable(city_r, fullfile(m.out, sprintf('sensitivity_correlation_309_CP_%d.csv', target_cp)));
disp('Sensitivity correlations for the 309 cities:');
disp(city_r);

function corr_table = correlations(T)
    T_base = T(T.ElasticityScenario == "baseline", :);
    T_low  = T(T.ElasticityScenario == "low", :);
    T_high = T(T.ElasticityScenario == "high", :);

    corr_output_low  = pearson(T_base.OutputChangePct, T_low.OutputChangePct);
    corr_output_high = pearson(T_base.OutputChangePct, T_high.OutputChangePct);

    corr_cva_low  = pearson(T_base.CVA, T_low.CVA);
    corr_cva_high = pearson(T_base.CVA, T_high.CVA);

    corr_co2_low  = pearson(T_base.CO2Reduction, T_low.CO2Reduction);
    corr_co2_high = pearson(T_base.CO2Reduction, T_high.CO2Reduction);

    corr_table = table( ...
        ["low";"high"], ...
        [corr_output_low; corr_output_high], ...
        [corr_cva_low; corr_cva_high], ...
        [corr_co2_low; corr_co2_high], ...
        'VariableNames', {'ElasticityScenario','Corr_OutputChange','Corr_CVA','Corr_CO2Reduction'} ...
    );
end

function r = pearson(x, y)
    R = corrcoef(x, y, 'Rows', 'complete');
    r = R(1,2);
end
