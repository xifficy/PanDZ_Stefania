#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <algorithm>
#include <stdexcept>
#include <cstdio>
#include <cstdlib>

#ifdef _WIN32
#define popen _popen
#define pclose _pclose
#endif

// Домашнее задание по ПАН. Вариант 17: ТУ-134.
// Начало: H=600 м, V=340 км/ч. Конец: H=8500 м, V=860 км/ч. Max thrust = 95% ном.

constexpr double PI = 3.14159265358979323846;

const double TU134_MASS = 47000.0;                 // начальная масса Ту-134, кг
const double TU134_WING_AREA = 127.3;              // площадь крыла Ту-134, м^2
const double TU134_NOMINAL_THRUST = 2 * 68600.0;   // 2 x Д-30, номинальная тяга, Н
const double MAX_THRUST_PERCENT = 0.95;            // 95% от номинальной
const double INITIAL_ALTITUDE = 600.0;
const double FINAL_ALTITUDE = 8500.0;                
const double INITIAL_VELOCITY = 340.0 / 3.6;       // 340 км/ч
const double FINAL_VELOCITY = 860.0 / 3.6;           // 860 км/ч
const double GRAVITY = 9.81;
const double R_AIR = 287.05;
const double MIN_MASS = 0.5 * TU134_MASS;

class CSVWriter {
private:
    std::ofstream file;
public:
    CSVWriter(const std::string& filename) {
        file.open(filename);
        if (!file.is_open()) {
            throw std::runtime_error("Cannot open file: " + filename);
        }
    }
    ~CSVWriter() {
        if (file.is_open()) file.close();
    }
    void writeRow(const std::vector<double>& row) {
        for (size_t i = 0; i < row.size(); ++i) {
            file << std::setprecision(6) << row[i];
            if (i < row.size() - 1) file << ",";
        }
        file << "\n";
    }
    void writeHeader(const std::vector<std::string>& headers) {
        for (size_t i = 0; i < headers.size(); ++i) {
            file << headers[i];
            if (i < headers.size() - 1) file << ",";
        }
        file << "\n";
    }
};

class TableInterpolator {
private:
    std::vector<double> altitudes, temperatures, pressures, densities, sound_speeds;
public:
    TableInterpolator() { initializeTableData(); }
private:
    void initializeTableData() {
        altitudes    = {0, 500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000};
        temperatures = {288.15, 284.9, 281.651, 275.154, 268.659, 262.166, 255.676,
                        249.187, 242.7, 236.215, 229.733, 223.252};
        pressures    = {1.01325e5, 9.54613e4, 8.98763e4, 7.95014e4, 7.01212e4, 6.16604e4,
                        5.40483e4, 4.72176e4, 4.11051e4, 3.56516e4, 3.08007e4, 2.64999e4};
        densities    = {1.22500, 1.16727, 1.11166, 1.00655, 0.909254, 0.819347, 0.736429,
                        0.660111, 0.590018, 0.526783, 0.467063, 0.413510};
        sound_speeds = {340.294, 338.37, 336.435, 332.532, 328.584, 324.589, 320.545,
                        316.452, 312.306, 308.105, 303.848, 299.532};
    }
public:
    double interpolate(double h, const std::vector<double>& x, const std::vector<double>& y) const {
        if (h <= x[0]) return y[0];
        if (h >= x.back()) return y.back();
        for (size_t i = 0; i < x.size() - 1; ++i) {
            if (h >= x[i] && h <= x[i+1]) {
                double t = (h - x[i]) / (x[i+1] - x[i]);
                return y[i] + t * (y[i+1] - y[i]);
            }
        }
        return y.back();
    }
    double getTemperature(double h) const { return interpolate(h, altitudes, temperatures); }
    double getPressure(double h)    const { return interpolate(h, altitudes, pressures); }
    double getDensity(double h)     const { return interpolate(h, altitudes, densities); }
    double getSoundSpeed(double h)  const { return interpolate(h, altitudes, sound_speeds); }
    double getMach(double V, double h) const { return V / getSoundSpeed(h); }
};

class TrajectoryPoint {
public:
    double time, x, y, V, Vx, Vy, theta, alpha, fuel, mass, acceleration, mach;

    TrajectoryPoint(double t = 0, double xx = 0, double yy = 0, double vv = 0,
                   double vxx = 0, double vyy = 0, double th = 0, double al = 0,
                   double f = 0, double m = TU134_MASS, double acc = 0, double mch = 0)
        : time(t), x(xx), y(yy), V(vv), Vx(vxx), Vy(vyy), theta(th), alpha(al),
          fuel(f), mass(m), acceleration(acc), mach(mch) {}

    void print() const {
        std::cout << std::fixed << std::setprecision(1);
        std::cout << "t=" << time << "с, H=" << y << "м, V=" << V*3.6 << "км/ч, ";
        std::cout << "Vy=" << Vy << "м/с, θ=" << theta*180/PI << "°";
        std::cout << ", масса=" << mass << "кг" << std::endl;
    }
};

class Trajectory {
private:
    std::vector<TrajectoryPoint> points;
public:
    Trajectory() {}
    void addPoint(const TrajectoryPoint& point) { points.push_back(point); }
    const std::vector<TrajectoryPoint>& getPoints() const { return points; }
    double getTotalTime() const { return points.empty() ? 0 : points.back().time; }
    double getTotalFuel() const { return points.empty() ? 0 : points.back().fuel; }

    void saveToCSV(const std::string& filename) {
        CSVWriter csv(filename);
        csv.writeHeader({"time_s", "distance_m", "altitude_m", "velocity_ms", "velocity_kmh",
                        "vertical_velocity_ms", "theta_deg", "alpha_deg",
                        "fuel_kg", "mass_kg", "acceleration_ms2", "mach_number"});
        for (const auto& point : points) {
            std::vector<double> row_data = {
                point.time, point.x, point.y, point.V, point.V * 3.6,
                point.Vy, point.theta * 180/PI, point.alpha * 180/PI,
                point.fuel, point.mass, point.acceleration, point.mach
            };
            csv.writeRow(row_data);
        }
        std::cout << "Траектория сохранена в файл: " << filename << std::endl;
    }

    
    void plotTrajectory() const {
        const std::string script = "tu134_variant17_plot.plt";
        {
            std::ofstream f(script);
            if (!f) {
                std::cerr << "Не удалось открыть " << script << "\n";
                return;
            }

      
            f << "$altitude << EOD\n";
            for (const auto& p : points) f << p.time << " " << p.y << "\n";
            f << "EOD\n";

            f << "$velocity << EOD\n";
            for (const auto& p : points) f << p.time << " " << p.V * 3.6 << "\n";
            f << "EOD\n";

            f << "$theta_data << EOD\n";
            for (const auto& p : points) f << p.time << " " << p.theta * 180.0 / PI << "\n";
            f << "EOD\n";

            f << "$mass_data << EOD\n";
            for (const auto& p : points) f << p.time << " " << p.mass << "\n";
            f << "EOD\n";

            // ---- multiplot ----
            f << "set terminal wxt size 1200,800 font 'Arial,10'\n";
            f << "set multiplot layout 2,2 title 'Параметры полета ТУ-134, вариант 17'\n";

            f << "set title 'Высота от времени'\n";
            f << "set xlabel 't, c'; set ylabel 'H, м'; set grid\n";
            f << "plot $altitude with lines lw 2 lc 'blue' title 'Высота'\n";

            f << "set title 'Скорость от времени'\n";
            f << "set xlabel 't, c'; set ylabel 'V, км/ч'; set grid\n";
            f << "plot $velocity with lines lw 2 lc 'red' title 'Скорость'\n";

            f << "set title 'Угол траектории'\n";
            f << "set xlabel 't, c'; set ylabel 'theta, град'; set grid\n";
            f << "plot $theta_data with lines lw 2 lc 'dark-green' title 'theta'\n";

            f << "set title 'Масса ЛА'\n";
            f << "set xlabel 't, c'; set ylabel 'm, кг'; set grid\n";
            f << "plot $mass_data with lines lw 2 lc 'dark-violet' title 'Масса'\n";

            f << "unset multiplot\n";
        }

#ifdef _WIN32
     
        int rc = std::system(("start \"\" gnuplot -persistent " + script).c_str());
#else
        int rc = std::system(("gnuplot -persistent " + script + " &").c_str());
#endif
        if (rc != 0) {
            std::cerr << "Не удалось запустить gnuplot. "
                         "Проверьте, что gnuplot установлен и доступен в PATH.\n";
            return;
        }
        std::cout << "Скрипт графиков: " << script
                  << "\nGnuplot запущен в отдельном процессе, программа завершается.\n";
    }
};

class Aircraft {
public:
    double wing_area;
    double initial_mass;
    double thrust;
    double fuel_flow;
    double Cx0, K, Cy_max;
    TableInterpolator env;

    Aircraft(double m = TU134_MASS, double wing = TU134_WING_AREA)
        : wing_area(wing), initial_mass(m) {
        thrust    = TU134_NOMINAL_THRUST * MAX_THRUST_PERCENT;
        fuel_flow = 2.5;
        Cx0 = 0.02;
        K   = 0.05;
        Cy_max = 1.2;
    }

    double getLiftCoefficient(double alpha) const {
        double Cl = 5.0 * alpha;
        return std::max(-Cy_max, std::min(Cy_max, Cl));
    }

    double getDragCoefficient(double Cl) const {
        return Cx0 + K * Cl * Cl;
    }

    double computeLiftForce(double V, double H, double alpha) const {
        double rho = env.getDensity(H);
        double q   = 0.5 * rho * V * V;
        return getLiftCoefficient(alpha) * wing_area * q;
    }

    double computeDragForce(double V, double H, double alpha) const {
        double rho = env.getDensity(H);
        double q   = 0.5 * rho * V * V;
        double Cl  = getLiftCoefficient(alpha);
        double Cd  = getDragCoefficient(Cl);
        double M   = env.getMach(V, H);
        // учет сжимаемости: рост Cx при приближении к Mпред ≈ 0.82 для Ту-134
        if (M > 0.70) {
            Cd += 0.075 * std::pow((M - 0.70) / 0.10, 2);
        }
        return Cd * wing_area * q;
    }

    TrajectoryPoint updateState(const TrajectoryPoint& current, double dt, double alpha_control) {
        TrajectoryPoint next = current;

        alpha_control = std::max(-0.1, std::min(0.2, alpha_control));

        double lift = computeLiftForce(current.V, current.y, alpha_control);
        double drag = computeDragForce(current.V, current.y, alpha_control);
        double m    = current.mass;

        double Vdot     = (thrust * std::cos(alpha_control) - drag) / m
                          - GRAVITY * std::sin(current.theta);
        double thetadot = (lift + thrust * std::sin(alpha_control)
                           - m * GRAVITY * std::cos(current.theta))
                          / (m * std::max(current.V, 1.0));

        next.V     = std::max(10.0, current.V + Vdot * dt);
        next.theta = std::max(-0.5, std::min(0.5, current.theta + thetadot * dt));

        next.Vx = next.V * std::cos(next.theta);
        next.Vy = next.V * std::sin(next.theta);
        next.x  = current.x + next.Vx * dt;
        next.y  = current.y + next.Vy * dt;

        if (next.y < 0) { next.y = 10.0; next.Vy = std::max(0.0, next.Vy); }

        next.alpha        = alpha_control;
        next.mach         = env.getMach(next.V, next.y);
        next.acceleration = Vdot;

        double dfuel = fuel_flow * dt;
        if (current.mass - dfuel > MIN_MASS) {
            next.fuel = current.fuel + dfuel;
            next.mass = current.mass - dfuel;
        } else {
            next.fuel = current.fuel;
            next.mass = MIN_MASS;
        }

        thrust = TU134_NOMINAL_THRUST * MAX_THRUST_PERCENT * (next.mass / initial_mass);

        next.time = current.time + dt;
        return next;
    }

    double getInitialMass() const { return initial_mass; }
};

class DynamicProgrammingSolver {
public:
    Trajectory computeOptimalTrajectory(Aircraft& ac, double time_max = 900.0) {
        Trajectory trajectory;
        double dt = 1.0;

        TrajectoryPoint start;
        start.time  = 0;
        start.x     = 0;
        start.y     = INITIAL_ALTITUDE;
        start.V     = INITIAL_VELOCITY;
        start.theta = 0.05;
        start.Vx    = start.V * std::cos(start.theta);
        start.Vy    = start.V * std::sin(start.theta);
        start.alpha = 0.03;
        start.fuel  = 0;
        start.mass  = ac.getInitialMass();
        start.acceleration = 0;
        start.mach  = ac.env.getMach(start.V, start.y);

        TrajectoryPoint current = start;
        trajectory.addPoint(current);

        std::cout << "Целевая высота: " << FINAL_ALTITUDE << " м\n";
        std::cout << "Целевая скорость: " << FINAL_VELOCITY * 3.6 << " км/ч\n";
        std::cout << "Время моделирования: " << time_max << " с\n\n";

        int step = 0;
        bool target_reached = false;

        while (current.time < time_max && !target_reached) {
            step++;

            double rho = ac.env.getDensity(current.y);
            double q   = 0.5 * rho * current.V * current.V;
            double alpha_control = 0.0;

            bool at_altitude = current.y >= FINAL_ALTITUDE * 0.99;

            if (!at_altitude) {
                double Vy_target;
                if (current.y < FINAL_ALTITUDE * 0.9) {
                    Vy_target = 15.0;
                } else {
                    double rem = (FINAL_ALTITUDE - current.y) / (FINAL_ALTITUDE * 0.1);
                    Vy_target = 3.0 + 12.0 * std::max(0.0, rem);
                }
                double sin_theta = Vy_target / std::max(current.V, 1.0);
                sin_theta        = std::max(-0.99, std::min(0.99, sin_theta));
                double theta_tgt = std::asin(sin_theta);

                double Cl_level  = current.mass * GRAVITY * std::cos(current.theta)
                                   / (q * ac.wing_area);
                double Cl_target = Cl_level + 2.0 * (theta_tgt - current.theta);

                Cl_target = std::max(-ac.Cy_max, std::min(ac.Cy_max, Cl_target));
                alpha_control = Cl_target / 5.0;
                alpha_control = std::max(-0.1, std::min(0.2, alpha_control));
            } else {
                double Cl_level  = current.mass * GRAVITY / (q * ac.wing_area);
                double Cl_target = Cl_level - 1.0 * current.theta;
                Cl_target = std::max(0.0, std::min(ac.Cy_max, Cl_target));
                alpha_control = Cl_target / 5.0;
                alpha_control = std::max(-0.1, std::min(0.2, alpha_control));
            }

            current = ac.updateState(current, dt, alpha_control);
            trajectory.addPoint(current);

            if (step % 30 == 0) {
                std::cout << "t=" << current.time << "с: ";
                std::cout << "H=" << current.y << "м, ";
                std::cout << "V=" << current.V * 3.6 << "км/ч, ";
                std::cout << "Vy=" << current.Vy << "м/с, ";
                std::cout << "θ=" << current.theta * 180/PI << "°\n";
            }

            if (current.y >= FINAL_ALTITUDE * 0.99
                && current.V >= FINAL_VELOCITY * 0.98) {
                target_reached = true;
                std::cout << "\nЦЕЛЬ ДОСТИГНУТА (высота и скорость)!\n";
            }

            if (current.y > 20000 || current.V > 1000) {
                std::cout << "Прервано: нефизичные значения\n";
                break;
            }
        }

        std::cout << "Высота: " << current.y << " м ("
                  << (current.y / FINAL_ALTITUDE * 100) << "% от цели)\n";
        std::cout << "Скорость: " << current.V * 3.6 << " км/ч\n";
        std::cout << "Время: " << current.time << " с\n";
        std::cout << "Расход топлива: " << current.fuel << " кг\n";
        std::cout << "Число Маха: " << current.mach << "\n";
        return trajectory;
    }
};

int main() {
    try {
        Aircraft tu134;
        DynamicProgrammingSolver solver;
        Trajectory trajectory = solver.computeOptimalTrajectory(tu134, 1200.0);
        trajectory.saveToCSV("tu134_variant17_trajectory.csv");
        trajectory.plotTrajectory();
    } catch (const std::exception& e) {
        std::cerr << "ОШИБКА: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}
