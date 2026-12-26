function model = wheel_accel_model()
%WHEEL_ACCEL_MODEL Fit and export the two no-slip wheel accelerations.
%   model = wheel_accel_model() writes wheel_accel_model.hpp next to this
%   file. [alpha, a] = model.predict(l_l, l_r, angles, torques) uses the same
%   float fit. Both outputs are [left; right]: alpha is the absolute wheel
%   angular acceleration in rad/s^2, and a is the rolling acceleration in m/s^2.
%   Lengths are in m, angles = [leg_l, leg_r, pitch] in rad, and
%   torques = [wheel_l, wheel_r, hip_l, hip_r] in N*m (equation.m signs).
%   Use the fitted coefficients within length_limits_m.

folder = fileparts(mfilename('fullpath'));
model_folder = fullfile(fileparts(folder), 'function');
original_path = path;
restore_path = onCleanup(@() path(original_path));
addpath(model_folder);
[params, leg_fit, limits, wheel_radius] = read_parameters(fullfile(model_folder, 'param.m'));
dynamics = load_dynamics(fullfile(model_folder, 'equation.m'));

degree = 5;
[left_power, right_power] = ndgrid(0:degree);
terms = left_power + right_power <= degree;
exponents = [left_power(terms), right_power(terms)];
center = single(mean(limits));
half_span = single(diff(limits) / 2);

train_lengths = linspace(limits(1), limits(2), 19);
[left, right] = ndgrid(train_lengths);
left_scaled = (left(:) - double(center)) / double(half_span);
right_scaled = (right(:) - double(center)) / double(half_span);
design = left_scaled .^ (exponents(:,1).') .* right_scaled .^ (exponents(:,2).');
targets = sample_coefficients(dynamics, params, leg_fit, left(:), right(:));
coefficients = reshape(single(design \ targets), size(exponents, 1), 8, 2);

validation_edges = linspace(limits(1), limits(2), 37);
validation_lengths = [limits(1), ...
    (validation_edges(1:end-1) + validation_edges(2:end)) / 2, limits(2)];
[left, right] = ndgrid(validation_lengths);
reference = sample_coefficients(dynamics, params, leg_fit, left(:), right(:));
estimated = zeros(size(reference));
for k = 1:numel(left)
    basis = evaluate_basis(left(k), right(k), center, half_span, exponents);
    mapping = evaluate_mapping(basis, coefficients);
    estimated(k,:) = reshape(double(mapping.'), 1, []);
end

error_by_coefficient = max(abs(estimated - reference), [], 1);
reference_scale = max(1, max(abs(reference), [], 1));
max_error = max(error_by_coefficient ./ reference_scale);
assert(isfinite(max_error) && max_error < 0.002, ...
    'Wheel acceleration fit exceeded 0.2%% (measured %.5f%%).', 100 * max_error);

header_path = fullfile(folder, 'wheel_accel_model.hpp');
export_header(header_path, limits, center, half_span, exponents, coefficients, wheel_radius);

model = struct('length_limits_m', limits, 'length_center_m', center, ...
    'length_half_span_m', half_span, 'exponents', exponents, ...
    'coefficients', coefficients, 'max_normalized_coefficient_error', max_error, ...
    'header_path', header_path, 'wheel_radius_m', wheel_radius);
% coefficients(term, feature, wheel), features = [angles, torques, 1].
model.predict = @(l_l, l_r, angles, torques) predict( ...
    l_l, l_r, angles, torques, single(limits), center, half_span, exponents, coefficients, wheel_radius);
fprintf('Generated %s\n', header_path);
fprintf('Max normalized coefficient error on validation grid: %.5f%%\n', 100 * max_error);
end

function [params, leg_fit, limits, wheel_radius] = read_parameters(path)
source = fileread(path);
save_section = regexp(source, '(?m)^script_dir\s*=\s*fileparts\s*\(', 'once');
assert(~isempty(save_section), 'Could not locate the parameter export section in %s.', path);
eval(source(1:save_section-1));  % Evaluate the project's parameters without saving its MAT file.

wheel_radius = single(R_w_val);
assert(isfinite(wheel_radius) && wheel_radius > 0, 'Wheel radius must be finite and positive.');
limits = [min(l_1D_vec), max(l_1D_vec)];
leg_fit = [polyfit(l_1D_vec, lw_1D_vec, 3); ...
    polyfit(l_1D_vec, lb_1D_vec, 3); ...
    polyfit(l_1D_vec, Ileg_1D_vec, 3)];
params = [g_val, R_w_val, R_l_val, l_c_val, phi_c_val, m_w_val, ...
    m_l_l_val, m_l_r_val, m_b_val, I_w_val, I_b_val, I_zz_val];
end

function dynamics = load_dynamics(path)
run(path);
variables = [g, R_w, R_l, l_c, phi_c, m_w, m_l_l, m_l_r, m_b, I_w, I_b, I_zz, ...
    l_l, l_r, l_w_l, l_w_r, l_b_l, l_b_r, I_l_l, I_l_r, sym('beta','real')];
dynamics = matlabFunction([A_orig, B_x, B_u, B_offset], 'Vars', {variables});
end

function samples = sample_coefficients(dynamics, params, leg_fit, left, right)
samples = zeros(numel(left), 16);
g = params(1);
xc = params(4)*sin(params(5));
ml = params(7:8).';
mb = params(9);
for k = 1:numel(left)
    l_l = left(k);
    l_r = right(k);
    L = [l_l;l_r];
    lw = polyval(leg_fit(1,:), L);
    lb = polyval(leg_fit(2,:), L);
    Il = polyval(leg_fit(3,:), L);
    Xeq = solve_trim(L,lw,lb,ml,mb,xc,g);
    matrix = dynamics([params, L.', lw.', lb.', Il.', Xeq(5)]);
    % B_offset 已含 -B_u*Ueq，绝对腿角输入还需扣除 B_x*Xeq。
    matrix(:,end) = matrix(:,end) - matrix(:,6:8)*Xeq([5 7 9]);
    assert(isreal(matrix) && all(isfinite(matrix), 'all') && rcond(matrix(:,1:5)) > 1e-8, ...
        'Invalid dynamics at leg lengths %.6f m and %.6f m.', l_l, l_r);
    accelerations = matrix(:,1:5) \ matrix(:,6:end);
    samples(k,:) = reshape(accelerations(1:2,:).', 1, []);
end
end

function basis = evaluate_basis(l_l, l_r, center, half_span, exponents)
left = (single(l_l) - center) / half_span;
right = (single(l_r) - center) / half_span;
degree = max(exponents, [], 'all');
left_power = ones(1, degree + 1, 'single');
right_power = left_power;
for k = 2:degree + 1
    left_power(k) = left_power(k - 1) * left;
    right_power(k) = right_power(k - 1) * right;
end
basis = left_power(exponents(:,1) + 1) .* right_power(exponents(:,2) + 1);
end

function mapping = evaluate_mapping(basis, coefficients)
mapping = zeros(2, 8, 'single');
for wheel = 1:2
    for feature = 1:8
        for k = 1:numel(basis)
            mapping(wheel, feature) = mapping(wheel, feature) + ...
                basis(k) * coefficients(k, feature, wheel);
        end
    end
end
end

function [alpha, a] = predict(l_l, l_r, angles, torques, limits, center, half_span, exponents, coefficients, wheel_radius)
validateattributes(l_l, {'numeric'}, {'real', 'scalar'});
validateattributes(l_r, {'numeric'}, {'real', 'scalar'});
validateattributes(angles, {'numeric'}, {'real', 'vector', 'numel', 3});
validateattributes(torques, {'numeric'}, {'real', 'vector', 'numel', 4});
lengths = single([l_l; l_r]);
features = [single(angles(:)); single(torques(:)); single(1)];
assert(all(isfinite(lengths)) && all(isfinite(features)), 'Inputs must be finite in single precision.');
assert(all(lengths >= limits(1) & lengths <= limits(2)), ...
    'Both leg lengths must be within the fitted range.');

basis = evaluate_basis(lengths(1), lengths(2), center, half_span, exponents);
mapping = evaluate_mapping(basis, coefficients);
alpha = zeros(2, 1, 'single');
for k = 1:numel(features)
    alpha = alpha + mapping(:,k) * features(k);
end
a = wheel_radius * alpha;
assert(all(isfinite(alpha)) && all(isfinite(a)), 'Wheel acceleration overflowed single precision.');
end

function export_header(path, limits, center, half_span, exponents, coefficients, wheel_radius)
exponent_lines = sprintf('    {%d, %d},\n', exponents.');
coefficient_lines = '';
for wheel = 1:2
    coefficient_lines = [coefficient_lines, sprintf('    {\n')]; %#ok<AGROW>
    for feature = 1:8
        values = compose('%.9ef', double(coefficients(:,feature,wheel)));
        coefficient_lines = [coefficient_lines, ...
            sprintf('        {%s},\n', strjoin(values, ', '))]; %#ok<AGROW>
    end
    coefficient_lines = [coefficient_lines, sprintf('    },\n')]; %#ok<AGROW>
end

lines = [
    "#pragma once"
    ""
    "// Generated by wheel_accel_model.m from function/param.m and function/equation.m."
    "#include <cmath>"
    "#include <cstddef>"
    "#include <limits>"
    ""
    "namespace wheel_accel_model {"
    compose("inline constexpr float min_leg_length_m = %.9ef;", limits(1))
    compose("inline constexpr float max_leg_length_m = %.9ef;", limits(2))
    compose("inline constexpr float wheel_radius_m = %.9ef;", double(wheel_radius))
    ""
    "struct WheelAcceleration {"
    "    float left_angular_rad_s2;"
    "    float right_angular_rad_s2;"
    "    float left_linear_m_s2;"
    "    float right_linear_m_s2;"
    "};"
    ""
    "namespace detail {"
    compose("inline constexpr float leg_center_m = %.9ef;", double(center))
    compose("inline constexpr float leg_half_span_m = %.9ef;", double(half_span))
    compose("inline constexpr std::size_t degree = %d;", max(exponents, [], 'all'))
    compose("inline constexpr std::size_t terms = %d;", size(exponents, 1))
    "inline constexpr unsigned char exponents[terms][2] = {"
    string(strip(exponent_lines, 'right', newline))
    "};"
    "// [wheel][feature][term], features = [three angles, four torques, 1]."
    "inline constexpr float coefficients[2][8][terms] = {"
    string(strip(coefficient_lines, 'right', newline))
    "};"
    "} // namespace detail"
    ""
    "// Angles [left leg, right leg, body pitch] in rad, relative to vertical (forward tilt positive)."
    "// Torques [left wheel, right wheel, left hip, right hip] in N*m (equation.m signs)."
    "// Absolute angular acceleration and equivalent rolling acceleration (radius * angular)."
    "// Positive for forward rolling. All fields are NaN for invalid inputs or results."
    "inline WheelAcceleration predict_wheel_accel(float leg_l_m, float leg_r_m,"
    "                                             const float (&angles_rad)[3],"
    "                                             const float (&torques_nm)[4]) noexcept {"
    "    constexpr float nan = std::numeric_limits<float>::quiet_NaN();"
    "    constexpr WheelAcceleration invalid{nan, nan, nan, nan};"
    "    if (!std::isfinite(leg_l_m) || !std::isfinite(leg_r_m) ||"
    "        leg_l_m < min_leg_length_m || leg_l_m > max_leg_length_m ||"
    "        leg_r_m < min_leg_length_m || leg_r_m > max_leg_length_m) {"
    "        return invalid;"
    "    }"
    "    for (float angle : angles_rad) {"
    "        if (!std::isfinite(angle)) return invalid;"
    "    }"
    "    for (float torque : torques_nm) {"
    "        if (!std::isfinite(torque)) return invalid;"
    "    }"
    ""
    "    const float left = (leg_l_m - detail::leg_center_m) / detail::leg_half_span_m;"
    "    const float right = (leg_r_m - detail::leg_center_m) / detail::leg_half_span_m;"
    "    float left_power[detail::degree + 1] = {1.0f};"
    "    float right_power[detail::degree + 1] = {1.0f};"
    "    for (std::size_t k = 1; k <= detail::degree; ++k) {"
    "        left_power[k] = left_power[k - 1] * left;"
    "        right_power[k] = right_power[k - 1] * right;"
    "    }"
    "    float basis[detail::terms];"
    "    for (std::size_t k = 0; k < detail::terms; ++k) {"
    "        basis[k] = left_power[detail::exponents[k][0]] * right_power[detail::exponents[k][1]];"
    "    }"
    ""
    "    const float features[8] = {angles_rad[0], angles_rad[1], angles_rad[2],"
    "                              torques_nm[0], torques_nm[1], torques_nm[2], torques_nm[3], 1.0f};"
    "    float result[2] = {};"
    "    for (std::size_t wheel = 0; wheel < 2; ++wheel) {"
    "        for (std::size_t feature = 0; feature < 8; ++feature) {"
    "            float weight = 0.0f;"
    "            for (std::size_t k = 0; k < detail::terms; ++k) {"
    "                weight += basis[k] * detail::coefficients[wheel][feature][k];"
    "            }"
    "            result[wheel] += weight * features[feature];"
    "        }"
    "    }"
    "    const float left_linear = wheel_radius_m * result[0];"
    "    const float right_linear = wheel_radius_m * result[1];"
    "    if (!std::isfinite(result[0]) || !std::isfinite(result[1]) ||"
    "        !std::isfinite(left_linear) || !std::isfinite(right_linear)) return invalid;"
    "    return {result[0], result[1], left_linear, right_linear};"
    "}"
    "} // namespace wheel_accel_model"
    ""
];

temporary = tempname(fileparts(path));
cleanup = onCleanup(@() delete_if_present(temporary));
write_text(temporary, char(join(lines, newline)));
[ok, message] = movefile(temporary, path, 'f');
assert(ok, 'Could not install the generated header: %s', message);
end

function write_text(path, content)
[stream, message] = fopen(path, 'w');
assert(stream >= 0, 'Could not open the generated header: %s', message);
cleanup = onCleanup(@() fclose(stream));
assert(fwrite(stream, content, 'char') == numel(content), 'Could not write the complete header.');
end

function delete_if_present(path)
if isfile(path)
    delete(path);
end
end
