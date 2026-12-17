#include "navref/fusion/tdcp_time_offset_calibrator.hpp"

#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <Eigen/Cholesky>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <utility>

namespace navref::fusion {
namespace {

constexpr int kStateDim = 21;
using StateVec = Eigen::Matrix<double, kStateDim, 1>;
using StateCov = Eigen::Matrix<double, kStateDim, kStateDim>;
using MeasJac = Eigen::Matrix<double, 3, kStateDim>;

struct RawImuTrace {
    std::vector<double> t_s;
    std::vector<Eigen::Vector3d> gyro;
    std::vector<Eigen::Vector3d> accel;
};

struct RawTdcpInterval {
    GnssTime t0_gpst{GnssTime::from_gpst_ns(0)};
    GnssTime t1_gpst{GnssTime::from_gpst_ns(0)};
    double t0_s{0.0};
    double t1_s{0.0};
    Eigen::Vector3d disp_ned{Eigen::Vector3d::Zero()};
    Eigen::Matrix3d cov_ned{Eigen::Matrix3d::Identity()};
    bool in_eval_set{false};
};

struct InitialEskfState {
    Eigen::Quaterniond q_nb{Eigen::Quaterniond::Identity()};
    Eigen::Vector3d v_ned{Eigen::Vector3d::Zero()};
    Eigen::Vector3d b_a{Eigen::Vector3d::Zero()};
    Eigen::Vector3d b_g{Eigen::Vector3d::Zero()};
};

/**
 * @brief Linearly interpolate body-frame angular rate and specific force at a continuous timestamp.
 * @param imu Monotonic IMU trace.
 * @param t_s Target timestamp in seconds relative to trace reference epoch.
 * @param out_gyro Interpolated gyro rate in rad/s.
 * @param out_accel Interpolated specific force in m/s^2.
 * @return True if t_s lies within [imu.t_s.front(), imu.t_s.back()].
 */
bool interpolate_imu(const RawImuTrace& imu, double t_s,
                     Eigen::Vector3d& out_gyro, Eigen::Vector3d& out_accel) noexcept {
    if (imu.t_s.size() < 2 || t_s < imu.t_s.front() || t_s > imu.t_s.back()) {
        return false;
    }
    auto it = std::lower_bound(imu.t_s.begin(), imu.t_s.end(), t_s);
    if (it == imu.t_s.begin()) {
        out_gyro = imu.gyro.front();
        out_accel = imu.accel.front();
        return true;
    }
    if (it == imu.t_s.end()) {
        out_gyro = imu.gyro.back();
        out_accel = imu.accel.back();
        return true;
    }
    const auto idx = static_cast<std::size_t>(it - imu.t_s.begin());
    const double t0 = imu.t_s[idx - 1];
    const double t1 = imu.t_s[idx];
    const double span = t1 - t0;
    if (span <= 0.0) {
        out_gyro = imu.gyro[idx];
        out_accel = imu.accel[idx];
        return true;
    }
    const double alpha = std::clamp((t_s - t0) / span, 0.0, 1.0);
    out_gyro = (1.0 - alpha) * imu.gyro[idx - 1] + alpha * imu.gyro[idx];
    out_accel = (1.0 - alpha) * imu.accel[idx - 1] + alpha * imu.accel[idx];
    return true;
}

/**
 * @brief Build a leveling rotation mapping body down direction (-mean_accel) to NED [0, 0, 1].
 * @param mean_accel Mean stationary body-frame specific force in m/s^2.
 * @return Body-to-leveled-NED rotation matrix.
 */
Eigen::Matrix3d level_rotation_from_accel(const Eigen::Vector3d& mean_accel) noexcept {
    const double norm = mean_accel.norm();
    if (!std::isfinite(norm) || norm < 1.0) {
        return Eigen::Matrix3d::Identity();
    }
    const Eigen::Vector3d down_b = -mean_accel / norm;
    const Eigen::Vector3d down_n(0.0, 0.0, 1.0);
    const double dot = std::clamp(down_b.dot(down_n), -1.0, 1.0);
    if (dot > 1.0 - 1e-12) {
        return Eigen::Matrix3d::Identity();
    }
    if (dot < -1.0 + 1e-12) {
        /* Exact 180-degree roll around body x-axis maps [0, 0, -1] to [0, 0, +1]. */
        Eigen::Matrix3d r = Eigen::Matrix3d::Identity();
        r(1, 1) = -1.0;
        r(2, 2) = -1.0;
        return r;
    }
    const Eigen::Vector3d axis = down_b.cross(down_n).normalized();
    const double angle = std::acos(dot);
    return Eigen::AngleAxisd(angle, axis).toRotationMatrix();
}

/**
 * @brief Apply exact sparse 21x21 ESKF covariance transition P <- F P F^T + Q in place.
 * @param P 21x21 symmetric error covariance matrix.
 * @param R_mid Midpoint body-to-NED rotation matrix.
 * @param R_dt_T Transpose of incremental body rotation exp(omega * dt).
 * @param f_mid Midpoint bias-corrected specific force in body frame (m/s^2).
 * @param dt Integration step duration in seconds.
 * @param policy Noise spectral densities.
 */
void propagate_covariance_sparse(
    StateCov& P,
    const Eigen::Matrix3d& R_mid,
    const Eigen::Matrix3d& R_dt_T,
    const Eigen::Vector3d& f_mid,
    double dt,
    const TdcpTimeOffsetPolicy& policy) noexcept {
    const Eigen::Matrix3d f_skew = so3::skew(f_mid);
    const Eigen::Matrix3d F_vt = -R_mid * f_skew * dt;
    const Eigen::Matrix3d F_vba = -R_mid * dt;
    const Eigen::Matrix3d F_pt = 0.5 * dt * F_vt;
    const Eigen::Matrix3d F_pba = 0.5 * dt * F_vba;

    /* Left multiply M = F * P (only rows 0..8 change; rows 9..20 are identity). */
    Eigen::Matrix<double, 9, kStateDim> top;
    top.block<3, kStateDim>(0, 0) =
        P.block<3, kStateDim>(0, 0) + dt * P.block<3, kStateDim>(3, 0) +
        F_pt * P.block<3, kStateDim>(6, 0) + F_pba * P.block<3, kStateDim>(9, 0);
    top.block<3, kStateDim>(3, 0) =
        P.block<3, kStateDim>(3, 0) +
        F_vt * P.block<3, kStateDim>(6, 0) + F_vba * P.block<3, kStateDim>(9, 0);
    top.block<3, kStateDim>(6, 0) =
        R_dt_T * P.block<3, kStateDim>(6, 0) - dt * P.block<3, kStateDim>(12, 0);
    P.block<9, kStateDim>(0, 0) = top;

    /* Right multiply P <- M * F^T (only columns 0..8 change). */
    Eigen::Matrix<double, kStateDim, 9> left;
    left.block<kStateDim, 3>(0, 0) =
        P.block<kStateDim, 3>(0, 0) + dt * P.block<kStateDim, 3>(0, 3) +
        P.block<kStateDim, 3>(0, 6) * F_pt.transpose() +
        P.block<kStateDim, 3>(0, 9) * F_pba.transpose();
    left.block<kStateDim, 3>(0, 3) =
        P.block<kStateDim, 3>(0, 3) +
        P.block<kStateDim, 3>(0, 6) * F_vt.transpose() +
        P.block<kStateDim, 3>(0, 9) * F_vba.transpose();
    left.block<kStateDim, 3>(0, 6) =
        P.block<kStateDim, 3>(0, 6) * R_dt_T.transpose() -
        dt * P.block<kStateDim, 3>(0, 12);
    P.block<kStateDim, 9>(0, 0) = left;

    /* Add discrete-time process noise Q_d. */
    const double qa = policy.accel_noise_mps2_per_sqrt_hz * policy.accel_noise_mps2_per_sqrt_hz;
    const double qg = policy.gyro_noise_radps_per_sqrt_hz * policy.gyro_noise_radps_per_sqrt_hz;
    const double qba = policy.accel_bias_rw_mps2_per_sqrt_s * policy.accel_bias_rw_mps2_per_sqrt_s;
    const double qbg = policy.gyro_bias_rw_radps_per_sqrt_s * policy.gyro_bias_rw_radps_per_sqrt_s;
    const double ql = policy.lever_arm_rw_m_per_sqrt_s * policy.lever_arm_rw_m_per_sqrt_s;

    const double q_pp = qa * (dt * dt * dt / 3.0);
    const double q_pv = qa * (dt * dt / 2.0);
    const double q_vv = qa * dt;
    const double q_tt = qg * dt;
    const double q_ba = qba * dt;
    const double q_bg = qbg * dt;
    const double q_ll = ql * dt;

    for (int i = 0; i < 3; ++i) {
        P(i, i) += q_pp;
        P(i, 3 + i) += q_pv;
        P(3 + i, i) += q_pv;
        P(3 + i, 3 + i) += q_vv;
        P(6 + i, 6 + i) += q_tt;
        P(9 + i, 9 + i) += q_ba;
        P(12 + i, 12 + i) += q_bg;
        P(15 + i, 15 + i) += q_ll;
    }
    P = 0.5 * (P + P.transpose());
}

/**
 * @brief Propagate nominal state and 21x21 covariance over [t_start, t_end] on the IMU anchor timeline.
 * @param imu Monotonic IMU trace.
 * @param t_start Integration start time on anchor timeline (s).
 * @param t_end Integration end time on anchor timeline (s).
 * @param g_ned Local gravity vector [0, 0, +g] in NED (m/s^2).
 * @param dp_ned Accumulated displacement state in NED (m).
 * @param v_ned Current velocity state in NED (m/s).
 * @param q_nb Current body-to-NED attitude quaternion.
 * @param b_a Current accelerometer bias in body frame (m/s^2).
 * @param b_g Current gyroscope bias in body frame (rad/s).
 * @param P 21x21 covariance matrix.
 * @param policy Filter policy.
 * @return True if fully integrated without exceeding max_imu_gap_s or bounds.
 */
bool propagate_interval(
    const RawImuTrace& imu,
    double t_start,
    double t_end,
    const Eigen::Vector3d& g_ned,
    Eigen::Vector3d& dp_ned,
    Eigen::Vector3d& v_ned,
    Eigen::Quaterniond& q_nb,
    const Eigen::Vector3d& b_a,
    const Eigen::Vector3d& b_g,
    StateCov& P,
    const TdcpTimeOffsetPolicy& policy) noexcept {
    if (t_end <= t_start) {
        return true;
    }
    Eigen::Vector3d w0 = Eigen::Vector3d::Zero();
    Eigen::Vector3d f0 = Eigen::Vector3d::Zero();
    Eigen::Vector3d w_end = Eigen::Vector3d::Zero();
    Eigen::Vector3d f_end = Eigen::Vector3d::Zero();
    if (!interpolate_imu(imu, t_start, w0, f0) || !interpolate_imu(imu, t_end, w_end, f_end)) {
        return false;
    }

    constexpr double kCovChunkMaxDtS = 0.1;
    double chunk_dt = 0.0;
    Eigen::Quaterniond q_chunk_start = q_nb;
    Eigen::Vector3d f_chunk_weighted = Eigen::Vector3d::Zero();

    auto flush_cov_chunk = [&]() {
        if (chunk_dt <= 0.0) {
            return;
        }
        const Eigen::Quaterniond q_delta = (q_chunk_start.conjugate() * q_nb).normalized();
        const Eigen::Quaterniond q_mid = q_chunk_start.slerp(0.5, q_nb).normalized();
        const Eigen::Vector3d f_mid = f_chunk_weighted / chunk_dt;
        propagate_covariance_sparse(
            P, q_mid.toRotationMatrix(), q_delta.toRotationMatrix().transpose(),
            f_mid, chunk_dt, policy);
        chunk_dt = 0.0;
        q_chunk_start = q_nb;
        f_chunk_weighted.setZero();
    };

    auto step_fn = [&](double dt, const Eigen::Vector3d& wa, const Eigen::Vector3d& fa,
                       const Eigen::Vector3d& wb, const Eigen::Vector3d& fb) -> bool {
        if (dt <= 0.0) {
            return true;
        }
        if (dt > policy.max_imu_gap_s) {
            return false;
        }
        const Eigen::Vector3d w_mid = 0.5 * (wa + wb) - b_g;
        const Eigen::Vector3d f_a = fa - b_a;
        const Eigen::Vector3d f_b = fb - b_a;
        const Eigen::Vector3d f_mid = 0.5 * (f_a + f_b);

        const Eigen::Quaterniond dq = so3::exp(w_mid * dt);
        const Eigen::Matrix3d R_0 = q_nb.toRotationMatrix();
        const Eigen::Quaterniond q_1 = (q_nb * dq).normalized();
        const Eigen::Matrix3d R_1 = q_1.toRotationMatrix();

        const Eigen::Vector3d a_ned = 0.5 * (R_0 * f_a + R_1 * f_b) + g_ned;
        dp_ned += v_ned * dt + 0.5 * a_ned * (dt * dt);
        v_ned += a_ned * dt;
        q_nb = q_1;

        chunk_dt += dt;
        f_chunk_weighted += f_mid * dt;
        if (chunk_dt >= kCovChunkMaxDtS) {
            flush_cov_chunk();
        }
        return true;
    };

    double t_curr = t_start;
    Eigen::Vector3d w_curr = w0;
    Eigen::Vector3d f_curr = f0;

    auto it = std::upper_bound(imu.t_s.begin(), imu.t_s.end(), t_start);
    while (it != imu.t_s.end() && *it < t_end) {
        const auto idx = static_cast<std::size_t>(it - imu.t_s.begin());
        const double t_next = *it;
        if (!step_fn(t_next - t_curr, w_curr, f_curr, imu.gyro[idx], imu.accel[idx])) {
            return false;
        }
        t_curr = t_next;
        w_curr = imu.gyro[idx];
        f_curr = imu.accel[idx];
        ++it;
    }
    if (!step_fn(t_end - t_curr, w_curr, f_curr, w_end, f_end)) {
        return false;
    }
    flush_cov_chunk();
    return true;
}

/**
 * @brief Perform stochastic cloning at the start of a TDCP interval: reset dp to 0 and clone q_nb to q_nb0.
 * @param dp_ned Nominal accumulated displacement reset to zero.
 * @param q_nb Current body-to-NED attitude.
 * @param q_nb0 Cloned start-of-interval body-to-NED attitude.
 * @param P 21x21 covariance matrix updated via J_clone P J_clone^T.
 */
void stochastic_clone_interval_start(
    Eigen::Vector3d& dp_ned,
    const Eigen::Quaterniond& q_nb,
    Eigen::Quaterniond& q_nb0,
    StateCov& P) noexcept {
    dp_ned.setZero();
    q_nb0 = q_nb;

    /* Copy rows/cols 6..8 (theta) into 18..20 (theta_0), and zero rows/cols 0..2 (dp). */
    P.block<3, kStateDim>(18, 0) = P.block<3, kStateDim>(6, 0);
    P.block<kStateDim, 3>(0, 18) = P.block<kStateDim, 3>(0, 6);
    P.block<3, 3>(18, 18) = P.block<3, 3>(6, 6);

    P.block<3, kStateDim>(0, 0).setZero();
    P.block<kStateDim, 3>(0, 0).setZero();
    P = 0.5 * (P + P.transpose());
}

/**
 * @brief Resolve deterministic initial 3D attitude, gyro bias and velocity from static gravity + 2D dynamic Kabsch alignment.
 * @param imu Monotonic IMU trace.
 * @param intervals Chronological TDCP intervals.
 * @param ref_offset_s Fixed reference time offset used only for initial coarse yaw alignment.
 * @param policy Calibration policy.
 * @return Initial nominal state held fixed across the candidate offset sweep.
 */
InitialEskfState resolve_initial_state(
    const RawImuTrace& imu,
    const std::vector<RawTdcpInterval>& intervals,
    double ref_offset_s,
    const TdcpTimeOffsetPolicy& policy) noexcept {
    InitialEskfState init;
    if (!intervals.empty()) {
        const double dt0 = intervals.front().t1_s - intervals.front().t0_s;
        if (dt0 > 0.0) {
            init.v_ned = intervals.front().disp_ned / dt0;
        }
    }

    /* Estimate initial leveling & gyro bias from stationary TDCP intervals if available. */
    Eigen::Vector3d f_sum = Eigen::Vector3d::Zero();
    Eigen::Vector3d w_sum = Eigen::Vector3d::Zero();
    std::size_t static_count = 0;
    std::size_t first_dynamic_idx = 0;
    bool found_dynamic = false;
    for (std::size_t k = 0; k < intervals.size(); ++k) {
        const auto& iv = intervals[k];
        const double dt = iv.t1_s - iv.t0_s;
        if (dt <= 0.0) {
            continue;
        }
        const double speed = iv.disp_ned.norm() / dt;
        if (speed > 0.25) {
            if (!found_dynamic) {
                first_dynamic_idx = k;
                found_dynamic = true;
            }
            continue;
        }
        if (found_dynamic) {
            continue;
        }
        const double ta = iv.t0_s - ref_offset_s;
        const double tb = iv.t1_s - ref_offset_s;
        auto it = std::lower_bound(imu.t_s.begin(), imu.t_s.end(), ta);
        while (it != imu.t_s.end() && *it <= tb) {
            const auto idx = static_cast<std::size_t>(it - imu.t_s.begin());
            f_sum += imu.accel[idx];
            w_sum += imu.gyro[idx];
            ++static_count;
            ++it;
        }
    }

    const bool have_static = static_count >= 20;
    if (have_static) {
        init.b_g = w_sum / static_cast<double>(static_count);
    } else {
        /* Fallback to 1 second of IMU samples starting at intervals.front().t0_s for leveling only. */
        const double t_anchor0 =
            !intervals.empty()
                ? std::clamp(intervals.front().t0_s - ref_offset_s, imu.t_s.front(), imu.t_s.back())
                : imu.t_s.front();
        const double t_end = std::min(imu.t_s.back(), t_anchor0 + 1.0);
        auto it = std::lower_bound(imu.t_s.begin(), imu.t_s.end(), t_anchor0);
        while (it != imu.t_s.end() && *it <= t_end) {
            const auto idx = static_cast<std::size_t>(it - imu.t_s.begin());
            f_sum += imu.accel[idx];
            ++static_count;
            ++it;
        }
    }

    if (policy.initial_attitude_body_to_ned) {
        init.q_nb = policy.initial_attitude_body_to_ned->normalized();
        return init;
    }

    const Eigen::Vector3d mean_f =
        static_count > 0 ? (f_sum / static_cast<double>(static_count))
                         : Eigen::Vector3d(0.0, 0.0, -policy.gravity_mps2);
    const Eigen::Matrix3d R_level0 = level_rotation_from_accel(mean_f);

    /* Closed-form 2D Kabsch yaw alignment starting at the first dynamic interval (avoids static gyro drift). */
    const Eigen::Vector3d g_ned(0.0, 0.0, policy.gravity_mps2);
    Eigen::Quaterniond q_level(R_level0);
    q_level.normalize();

    double c_sum = 0.0;
    double s_sum = 0.0;
    std::size_t aligned_pairs = 0;

    auto propagate_attitude_and_dv = [&](double t_a, double t_b,
                                         Eigen::Quaterniond& q_cur,
                                         Eigen::Vector3d& dv_out) -> bool {
        dv_out.setZero();
        if (t_b <= t_a) {
            return false;
        }
        Eigen::Vector3d wa, fa, wb, fb;
        if (!interpolate_imu(imu, t_a, wa, fa) || !interpolate_imu(imu, t_b, wb, fb)) {
            return false;
        }
        double tc = t_a;
        Eigen::Vector3d wc = wa;
        Eigen::Vector3d fc = fa;
        auto step_dv = [&](double dt, const Eigen::Vector3d& w1, const Eigen::Vector3d& f1,
                           const Eigen::Vector3d& w2, const Eigen::Vector3d& f2) -> bool {
            if (dt <= 0.0) {
                return true;
            }
            if (dt > policy.max_imu_gap_s) {
                return false;
            }
            const Eigen::Vector3d wm = 0.5 * (w1 + w2) - init.b_g;
            const Eigen::Matrix3d R0 = q_cur.toRotationMatrix();
            const Eigen::Quaterniond q1 = (q_cur * so3::exp(wm * dt)).normalized();
            const Eigen::Matrix3d R1 = q1.toRotationMatrix();
            const Eigen::Vector3d a_l = 0.5 * (R0 * f1 + R1 * f2) + g_ned;
            dv_out += a_l * dt;
            q_cur = q1;
            return true;
        };
        auto it = std::upper_bound(imu.t_s.begin(), imu.t_s.end(), t_a);
        while (it != imu.t_s.end() && *it < t_b) {
            const auto idx = static_cast<std::size_t>(it - imu.t_s.begin());
            if (!step_dv(*it - tc, wc, fc, imu.gyro[idx], imu.accel[idx])) {
                return false;
            }
            tc = *it;
            wc = imu.gyro[idx];
            fc = imu.accel[idx];
            ++it;
        }
        return step_dv(t_b - tc, wc, fc, wb, fb);
    };

    if (intervals.size() >= 2 && found_dynamic) {
        const std::size_t start_k = std::max<std::size_t>(1, first_dynamic_idx);
        double t_q = intervals[start_k - 1].t0_s - ref_offset_s;
        for (std::size_t k = start_k; k < intervals.size() && aligned_pairs < 60; ++k) {
            const auto& prev = intervals[k - 1];
            const auto& curr = intervals[k];
            const double dt_prev = prev.t1_s - prev.t0_s;
            const double dt_curr = curr.t1_s - curr.t0_s;
            if (dt_prev <= 0.0 || dt_curr <= 0.0) {
                continue;
            }
            const double t_mid_prev = 0.5 * (prev.t0_s + prev.t1_s) - ref_offset_s;
            const double t_mid_curr = 0.5 * (curr.t0_s + curr.t1_s) - ref_offset_s;
            if (t_mid_prev < imu.t_s.front() || t_mid_curr > imu.t_s.back()) {
                continue;
            }
            /* Catch up leveled attitude to t_mid_prev. */
            if (t_mid_prev > t_q) {
                Eigen::Vector3d dummy_dv;
                if (!propagate_attitude_and_dv(t_q, t_mid_prev, q_level, dummy_dv)) {
                    /* Re-level if an IMU gap occurred before excitation started. */
                    q_level = Eigen::Quaterniond(R_level0).normalized();
                    t_q = t_mid_prev;
                    continue;
                }
                t_q = t_mid_prev;
            }
            Eigen::Vector3d dv_level;
            if (!propagate_attitude_and_dv(t_mid_prev, t_mid_curr, q_level, dv_level)) {
                q_level = Eigen::Quaterniond(R_level0).normalized();
                t_q = t_mid_curr;
                continue;
            }
            t_q = t_mid_curr;

            if (std::abs(curr.t0_s - prev.t1_s) > 0.1) {
                continue;
            }
            const Eigen::Vector3d dv_ned = (curr.disp_ned / dt_curr) - (prev.disp_ned / dt_prev);
            const double dv_horiz = std::hypot(dv_ned.x(), dv_ned.y());
            const double dv_lev_horiz = std::hypot(dv_level.x(), dv_level.y());
            if (dv_horiz > 0.3 && dv_lev_horiz > 0.3) {
                c_sum += dv_level.x() * dv_ned.x() + dv_level.y() * dv_ned.y();
                s_sum += dv_level.x() * dv_ned.y() - dv_level.y() * dv_ned.x();
                ++aligned_pairs;
            }
        }
    }

    double yaw0 = 0.0;
    if (aligned_pairs > 0 && std::hypot(c_sum, s_sum) > 1e-3) {
        yaw0 = std::atan2(s_sum, c_sum);
    }
    const Eigen::Matrix3d R_z =
        Eigen::AngleAxisd(yaw0, Eigen::Vector3d::UnitZ()).toRotationMatrix();
    init.q_nb = Eigen::Quaterniond(R_z * R_level0).normalized();
    return init;
}

/**
 * @brief Parse, validate and convert inputs into relative-second traces with a fixed evaluation mask.
 * @param imu_samples Input IMU samples.
 * @param tdcp_intervals Input TDCP intervals.
 * @param min_offset_s Minimum offset requiring IMU coverage.
 * @param max_offset_s Maximum offset requiring IMU coverage.
 * @param policy Calibration policy.
 * @param out_imu Output monotonic IMU trace.
 * @param out_intervals Output TDCP intervals with fixed evaluation mask.
 * @param out_eval_count Number of intervals in the fixed evaluation set.
 * @param out_dynamic_count Number of dynamically excited intervals in the evaluation set.
 * @return True if inputs are strictly valid and finite.
 */
bool prepare_traces(
    const std::vector<ImuCalibrationSample>& imu_samples,
    const std::vector<TdcpCalibrationInterval>& tdcp_intervals,
    double min_offset_s,
    double max_offset_s,
    const TdcpTimeOffsetPolicy& policy,
    RawImuTrace& out_imu,
    std::vector<RawTdcpInterval>& out_intervals,
    std::size_t& out_eval_count,
    std::size_t& out_dynamic_count) noexcept {
    if (imu_samples.size() < 2 || tdcp_intervals.empty()) {
        return false;
    }
    const GnssTime t_ref = imu_samples.front().anchor_time;
    out_imu.t_s.clear();
    out_imu.gyro.clear();
    out_imu.accel.clear();
    out_imu.t_s.reserve(imu_samples.size());
    out_imu.gyro.reserve(imu_samples.size());
    out_imu.accel.reserve(imu_samples.size());

    for (std::size_t i = 0; i < imu_samples.size(); ++i) {
        const auto& s = imu_samples[i];
        if (!s.gyro_radps.allFinite() || !s.accel_mps2.allFinite()) {
            return false;
        }
        double ts = 0.0;
        try {
            ts = s.anchor_time.difference_seconds(t_ref);
        } catch (const std::overflow_error&) {
            return false;
        }
        if (!std::isfinite(ts) || (i > 0 && ts <= out_imu.t_s.back())) {
            return false;
        }
        out_imu.t_s.push_back(ts);
        out_imu.gyro.push_back(s.gyro_radps);
        out_imu.accel.push_back(s.accel_mps2);
    }

    std::optional<double> eval_start_s;
    std::optional<double> eval_end_s;
    try {
        if (policy.evaluation_start_time) {
            eval_start_s = policy.evaluation_start_time->difference_seconds(t_ref);
        }
        if (policy.evaluation_end_time) {
            eval_end_s = policy.evaluation_end_time->difference_seconds(t_ref);
        }
    } catch (const std::overflow_error&) {
        return false;
    }
    if (eval_start_s && eval_end_s && *eval_start_s >= *eval_end_s) {
        return false;
    }

    out_intervals.clear();
    out_intervals.reserve(tdcp_intervals.size());
    out_eval_count = 0;
    out_dynamic_count = 0;

    const double imu_min_t = out_imu.t_s.front();
    const double imu_max_t = out_imu.t_s.back();
    bool have_prev_iv = false;
    double prev_t1_s = 0.0;

    for (std::size_t i = 0; i < tdcp_intervals.size(); ++i) {
        const auto& iv = tdcp_intervals[i];
        if (!iv.displacement_ned_m.allFinite() || !iv.covariance_ned_m2.allFinite()) {
            return false;
        }
        Eigen::Matrix3d cov = 0.5 * (iv.covariance_ned_m2 + iv.covariance_ned_m2.transpose());
        Eigen::LLT<Eigen::Matrix3d> llt(cov);
        if (llt.info() != Eigen::Success) {
            return false;
        }
        double t0 = 0.0;
        double t1 = 0.0;
        try {
            t0 = iv.t0.difference_seconds(t_ref);
            t1 = iv.t1.difference_seconds(t_ref);
        } catch (const std::overflow_error&) {
            return false;
        }
        if (!std::isfinite(t0) || !std::isfinite(t1) || t1 <= t0) {
            return false;
        }
        if (have_prev_iv && t0 < prev_t1_s - 1e-9) {
            return false;
        }
        prev_t1_s = t1;
        have_prev_iv = true;
        /* Require common IMU coverage across the entire search range [min_offset_s, max_offset_s]. */
        const bool covered_all = (t0 - max_offset_s >= imu_min_t) && (t1 - min_offset_s <= imu_max_t);
        if (!covered_all) {
            continue;
        }
        const bool in_window =
            (!eval_start_s || t1 >= *eval_start_s) && (!eval_end_s || t1 <= *eval_end_s);
        out_intervals.push_back(RawTdcpInterval{
            iv.t0, iv.t1, t0, t1, iv.displacement_ned_m, cov, in_window});
        if (in_window) {
            ++out_eval_count;
            if (iv.displacement_ned_m.norm() >= policy.min_dynamic_displacement_m) {
                ++out_dynamic_count;
            }
        }
    }
    return true;
}

/**
 * @brief Run one complete 21-state Delayed-State TDCP-ESKF pass at candidate_offset_s.
 * @param imu Monotonic IMU trace.
 * @param intervals Covered TDCP intervals with fixed evaluation flags.
 * @param init Deterministic initial nominal state.
 * @param candidate_offset_s Candidate physical time offset in seconds.
 * @param policy Calibration policy.
 * @param out_epoch_nlls Optional vector populated with per-evaluated-epoch primary NLL values.
 * @return Evaluation summary, or nullopt on numerical failure.
 */
std::optional<TdcpEskfEvaluation> run_eskf_pass(
    const RawImuTrace& imu,
    const std::vector<RawTdcpInterval>& intervals,
    const InitialEskfState& init,
    double candidate_offset_s,
    const TdcpTimeOffsetPolicy& policy,
    std::vector<double>* out_epoch_nlls = nullptr) noexcept {
    if (intervals.empty()) {
        return std::nullopt;
    }

    const Eigen::Vector3d g_ned(0.0, 0.0, policy.gravity_mps2);
    const Eigen::Matrix3d R_floor =
        Eigen::Matrix3d::Identity() * (policy.tdcp_sigma_floor_m * policy.tdcp_sigma_floor_m);

    Eigen::Vector3d dp_ned = Eigen::Vector3d::Zero();
    Eigen::Vector3d v_ned = init.v_ned;
    Eigen::Quaterniond q_nb = init.q_nb;
    Eigen::Quaterniond q_nb0 = init.q_nb;
    Eigen::Vector3d b_a = init.b_a;
    Eigen::Vector3d b_g = init.b_g;
    Eigen::Vector3d lever_b = policy.initial_lever_arm_body_m;

    StateCov P = StateCov::Zero();
    for (int i = 0; i < 3; ++i) {
        P(3 + i, 3 + i) = policy.initial_velocity_sigma_mps * policy.initial_velocity_sigma_mps;
        P(9 + i, 9 + i) =
            policy.initial_accel_bias_sigma_mps2 * policy.initial_accel_bias_sigma_mps2;
        P(12 + i, 12 + i) =
            policy.initial_gyro_bias_sigma_radps * policy.initial_gyro_bias_sigma_radps;
        P(15 + i, 15 + i) =
            policy.initial_lever_arm_sigma_m * policy.initial_lever_arm_sigma_m;
    }
    P(6, 6) = policy.initial_tilt_sigma_rad * policy.initial_tilt_sigma_rad;
    P(7, 7) = policy.initial_tilt_sigma_rad * policy.initial_tilt_sigma_rad;
    P(8, 8) = policy.initial_yaw_sigma_rad * policy.initial_yaw_sigma_rad;

    TdcpEskfEvaluation eval;
    eval.offset_s = candidate_offset_s;
    eval.initial_attitude_body_to_ned = init.q_nb;
    eval.residuals.reserve(intervals.size());
    if (out_epoch_nlls) {
        out_epoch_nlls->clear();
        out_epoch_nlls->reserve(intervals.size());
    }

    std::vector<double> horiz_err;
    horiz_err.reserve(intervals.size());
    double horiz_sq_sum = 0.0;

    bool have_active_time = false;
    double last_imu_t = 0.0;

    for (const auto& iv : intervals) {
        const double t0_imu = iv.t0_s - candidate_offset_s;
        const double t1_imu = iv.t1_s - candidate_offset_s;
        const double dt_iv = iv.t1_s - iv.t0_s;

        /* Propagate smoothly across any gap from previous TDCP end to current TDCP start. */
        if (have_active_time && t0_imu > last_imu_t + 1e-9) {
            const double gap = t0_imu - last_imu_t;
            const bool coasted = propagate_interval(
                imu, last_imu_t, t0_imu, g_ned, dp_ned, v_ned, q_nb, b_a, b_g, P, policy);
            if (!coasted) {
                /* True IMU dropout: inflate velocity and attitude covariance while retaining biases/lever arm. */
                v_ned = iv.disp_ned / dt_iv;
                P.block<3, kStateDim>(3, 0).setZero();
                P.block<kStateDim, 3>(0, 3).setZero();
                P.block<3, 3>(3, 3) =
                    Eigen::Matrix3d::Identity() *
                    (policy.initial_velocity_sigma_mps * policy.initial_velocity_sigma_mps);
                P(6, 6) += policy.initial_tilt_sigma_rad * policy.initial_tilt_sigma_rad;
                P(7, 7) += policy.initial_tilt_sigma_rad * policy.initial_tilt_sigma_rad;
                P(8, 8) += policy.initial_yaw_sigma_rad * policy.initial_yaw_sigma_rad;
            } else if (gap > policy.max_tdcp_coast_s) {
                /* Very long TDCP outage with continuous IMU: keep continuous q_nb but ensure velocity variance covers drift. */
                const double v_floor =
                    policy.initial_velocity_sigma_mps * policy.initial_velocity_sigma_mps;
                for (int i = 0; i < 3; ++i) {
                    P(3 + i, 3 + i) = std::max(P(3 + i, 3 + i), v_floor);
                }
            }
        }

        /* Stochastic cloning at interval start t0. */
        stochastic_clone_interval_start(dp_ned, q_nb, q_nb0, P);

        /* Propagate across [t0_imu, t1_imu]. */
        if (!propagate_interval(
                imu, t0_imu, t1_imu, g_ned, dp_ned, v_ned, q_nb, b_a, b_g, P, policy)) {
            return std::nullopt;
        }
        last_imu_t = t1_imu;
        have_active_time = true;

        /* Exact TDCP displacement prediction and 3x21 measurement Jacobian. */
        const Eigen::Matrix3d R1 = q_nb.toRotationMatrix();
        const Eigen::Matrix3d R0 = q_nb0.toRotationMatrix();
        const Eigen::Vector3d z_pred = dp_ned + (R1 - R0) * lever_b;
        const Eigen::Vector3d innov = iv.disp_ned - z_pred;

        MeasJac H = MeasJac::Zero();
        H.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
        H.block<3, 3>(0, 6) = -R1 * so3::skew(lever_b);
        H.block<3, 3>(0, 15) = R1 - R0;
        H.block<3, 3>(0, 18) = R0 * so3::skew(lever_b);

        const Eigen::Matrix3d R_eff = iv.cov_ned + R_floor;
        const Eigen::Matrix3d S_prior =
            0.5 * ((H * P * H.transpose() + R_eff) + (H * P * H.transpose() + R_eff).transpose());
        Eigen::LLT<Eigen::Matrix3d> llt_s(S_prior);
        if (llt_s.info() != Eigen::Success) {
            return std::nullopt;
        }
        const Eigen::Matrix3d L = llt_s.matrixL();
        const double logdet_s = 2.0 * (std::log(L(0, 0)) + std::log(L(1, 1)) + std::log(L(2, 2)));
        const Eigen::Vector3d whitened = L.triangularView<Eigen::Lower>().solve(innov);
        const double maha2 = whitened.squaredNorm();
        if (!std::isfinite(logdet_s) || !std::isfinite(maha2)) {
            return std::nullopt;
        }

        /* Everywhere-C^infty Student-t and Smooth Pseudo-Huber NLLs and continuous update weights. */
        const double nu = policy.student_t_dof;
        const double delta = policy.smooth_huber_delta;
        const double delta2 = delta * delta;
        const double t_nll = 0.5 * logdet_s + 0.5 * (nu + 3.0) * std::log(1.0 + maha2 / nu);
        const double h_nll = 0.5 * logdet_s + delta2 * (std::sqrt(1.0 + maha2 / delta2) - 1.0);

        const double w_raw =
            (policy.weighting == CalibrationWeighting::StudentT)
                ? (nu / (nu + maha2))
                : (1.0 / std::sqrt(1.0 + maha2 / delta2));
        const double weight = std::clamp(w_raw, 1e-6, 1.0);

        if (iv.in_eval_set) {
            ++eval.evaluated_intervals;
            eval.student_t_nll += t_nll;
            eval.smooth_huber_nll += h_nll;
            const double eh = std::hypot(innov.x(), innov.y());
            horiz_err.push_back(eh);
            horiz_sq_sum += eh * eh;
            eval.residuals.push_back(TdcpEpochResidual{
                iv.t0_gpst, iv.t1_gpst, innov, maha2, weight, t_nll, h_nll});
            if (out_epoch_nlls) {
                out_epoch_nlls->push_back(
                    policy.weighting == CalibrationWeighting::StudentT ? t_nll : h_nll);
            }
        }

        /* Continuous-weight Joseph-form Kalman update. */
        const Eigen::Matrix3d R_upd = R_eff / weight;
        const Eigen::Matrix3d S_upd =
            0.5 * ((H * P * H.transpose() + R_upd) + (H * P * H.transpose() + R_upd).transpose());
        Eigen::LLT<Eigen::Matrix3d> llt_upd(S_upd);
        if (llt_upd.info() != Eigen::Success) {
            return std::nullopt;
        }
        const Eigen::Matrix<double, kStateDim, 3> PHT = P * H.transpose();
        const Eigen::Matrix<double, kStateDim, 3> K = llt_upd.solve(PHT.transpose()).transpose();
        const StateVec dx = K * innov;
        if (!dx.allFinite()) {
            return std::nullopt;
        }

        const StateCov I_KH = StateCov::Identity() - K * H;
        P = I_KH * P * I_KH.transpose() + K * R_upd * K.transpose();
        P = 0.5 * (P + P.transpose());

        /* Inject error state on manifold + exact SO(3) right-Jacobian covariance reset. */
        dp_ned += dx.segment<3>(0);
        v_ned += dx.segment<3>(3);
        const Eigen::Vector3d dtheta = dx.segment<3>(6);
        const Eigen::Vector3d dtheta0 = dx.segment<3>(18);
        q_nb = so3::boxplus(q_nb, dtheta);
        b_a += dx.segment<3>(9);
        b_g += dx.segment<3>(12);
        lever_b += dx.segment<3>(15);
        q_nb0 = so3::boxplus(q_nb0, dtheta0);

        if (dtheta.norm() > 1e-6 || dtheta0.norm() > 1e-6) {
            const Eigen::Matrix3d Jr = so3::right_jacobian(dtheta);
            const Eigen::Matrix3d Jr0 = so3::right_jacobian(dtheta0);
            P.block<3, kStateDim>(6, 0) = Jr * P.block<3, kStateDim>(6, 0);
            P.block<kStateDim, 3>(0, 6) = P.block<kStateDim, 3>(0, 6) * Jr.transpose();
            P.block<3, kStateDim>(18, 0) = Jr0 * P.block<3, kStateDim>(18, 0);
            P.block<kStateDim, 3>(0, 18) = P.block<kStateDim, 3>(0, 18) * Jr0.transpose();
            P = 0.5 * (P + P.transpose());
        }
    }

    if (!horiz_err.empty()) {
        std::sort(horiz_err.begin(), horiz_err.end());
        const std::size_t mid = horiz_err.size() / 2;
        eval.horizontal_median_m = (horiz_err.size() % 2 == 1)
            ? horiz_err[mid]
            : 0.5 * (horiz_err[mid - 1] + horiz_err[mid]);
        eval.horizontal_rms_m = std::sqrt(horiz_sq_sum / static_cast<double>(horiz_err.size()));
    }
    eval.final_lever_arm_body_m = lever_b;
    eval.final_accel_bias_mps2 = b_a;
    eval.final_gyro_bias_radps = b_g;
    return eval;
}

/**
 * @brief Fit local quadratic y(x) = a*x^2 + b*x + c around an interior minimum for sub-grid optimum and curvature.
 * @param xs Grid offsets in seconds.
 * @param ys Objective values at grid offsets.
 * @param best_idx Interior index achieving minimum y.
 * @param out_opt Sub-grid optimal offset in seconds.
 * @param out_curvature Second derivative d^2y/dx^2 = 2*a in s^-2.
 * @return True if positive curvature parabola succeeded.
 */
bool fit_local_quadratic(
    const std::vector<double>& xs,
    const std::vector<double>& ys,
    std::size_t best_idx,
    double& out_opt,
    double& out_curvature) noexcept {
    if (xs.size() < 3 || best_idx == 0 || best_idx + 1 >= xs.size()) {
        return false;
    }
    const std::size_t lo = best_idx >= 3 ? best_idx - 3 : 0;
    const std::size_t hi = std::min(xs.size() - 1, best_idx + 3);
    const std::size_t m = hi - lo + 1;
    const double x0 = xs[best_idx];

    Eigen::MatrixXd A(static_cast<Eigen::Index>(m), 3);
    Eigen::VectorXd b(static_cast<Eigen::Index>(m));
    for (std::size_t i = 0; i < m; ++i) {
        const double dx = xs[lo + i] - x0;
        A(static_cast<Eigen::Index>(i), 0) = dx * dx;
        A(static_cast<Eigen::Index>(i), 1) = dx;
        A(static_cast<Eigen::Index>(i), 2) = 1.0;
        b(static_cast<Eigen::Index>(i)) = ys[lo + i];
    }
    const Eigen::Matrix3d ATA = A.transpose() * A;
    Eigen::LDLT<Eigen::Matrix3d> ldlt(ATA);
    if (ldlt.info() != Eigen::Success) {
        return false;
    }
    const Eigen::Vector3d coeff = ldlt.solve(A.transpose() * b);
    if (!coeff.allFinite() || coeff(0) <= 0.0) {
        return false;
    }
    const double dx_opt = -coeff(1) / (2.0 * coeff(0));
    out_opt = std::clamp(x0 + dx_opt, xs[best_idx - 1], xs[best_idx + 1]);
    out_curvature = 2.0 * coeff(0);
    return std::isfinite(out_opt) && std::isfinite(out_curvature) && out_curvature > 0.0;
}

/**
 * @brief Build a strictly increasing uniform grid covering both exact endpoints [lo, hi].
 * @param lo Lower endpoint in seconds.
 * @param hi Upper endpoint in seconds (must exceed lo).
 * @param target_step Nominal step spacing in seconds.
 * @return Vector of at least 3 uniformly spaced offsets starting at lo and ending at hi.
 */
std::vector<double> make_uniform_grid(double lo, double hi, double target_step) {
    const double span = hi - lo;
    const auto segments = std::max<std::size_t>(
        2, static_cast<std::size_t>(std::ceil((span / target_step) - 1e-9)));
    const std::size_t count = segments + 1;
    std::vector<double> grid;
    grid.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        if (i == 0) {
            grid.push_back(lo);
        } else if (i + 1 == count) {
            grid.push_back(hi);
        } else {
            grid.push_back(lo + span * (static_cast<double>(i) / static_cast<double>(segments)));
        }
    }
    return grid;
}

/**
 * @brief Return the primary profile NLL objective according to policy.weighting.
 * @param pt Profile point.
 * @param weighting Active weighting kernel.
 * @return Primary negative log-likelihood value.
 */
double primary_nll(const TimeOffsetProfilePoint& pt, CalibrationWeighting weighting) noexcept {
    return weighting == CalibrationWeighting::StudentT ? pt.student_t_nll : pt.smooth_huber_nll;
}

}

/**
 * @brief Export a conservative PhysicalOffsetCalibration for ChronosClockTracker.
 * @param source_id Nonempty provenance identifier for the calibration run.
 * @return Calibration record using max(profile_sigma_s, bootstrap_sigma_s), or nullopt if unsuccessful.
 */
std::optional<PhysicalOffsetCalibration>
TdcpTimeOffsetCalibrationResult::to_physical_offset_calibration(
    const std::string& source_id) const {
    if (status != TimeOffsetCalibrationStatus::Success || source_id.empty()) {
        return std::nullopt;
    }
    const double conservative_sigma = std::max(profile_sigma_s, bootstrap_sigma_s);
    PhysicalOffsetCalibration cal{source_id, optimal_offset_s, conservative_sigma};
    if (!valid_physical_offset_calibration(cal)) {
        return std::nullopt;
    }
    return cal;
}

/**
 * @brief Compute WGS-84 Somigliana normal gravity with free-air altitude correction.
 * @param latitude_rad Geodetic latitude in radians.
 * @param ellipsoidal_height_m Ellipsoidal height in metres.
 * @return Local normal gravity magnitude in m/s^2.
 */
double normal_gravity_mps2(double latitude_rad, double ellipsoidal_height_m) noexcept {
    constexpr double kG0 = 9.7803253359;
    constexpr double kSomiglianaK = 0.00193185265241;
    constexpr double kFreeAirRate = 3.086e-6;
    const double sin_lat = std::sin(latitude_rad);
    const double sin2 = sin_lat * sin_lat;
    const double g_ell =
        kG0 * (1.0 + kSomiglianaK * sin2) / std::sqrt(1.0 - kWgs84EccentricitySquared * sin2);
    return g_ell - kFreeAirRate * ellipsoidal_height_m;
}

/**
 * @brief Convert a solved ECEF TDCP displacement solution into a local NED calibration interval.
 * @param solution Valid multi-constellation TDCP displacement solution.
 * @param origin Geodetic reference point defining the local NED frame.
 * @return NED calibration interval, or nullopt if the solution or covariance is nonfinite/invalid.
 */
std::optional<TdcpCalibrationInterval> make_tdcp_calibration_interval(
    const TdcpSolution& solution, const atlas::GeodeticPosition& origin) noexcept {
    if (!solution.displacement_ecef_m.allFinite() || !solution.covariance.allFinite() ||
        !(solution.current_reception_time > solution.previous_reception_time)) {
        return std::nullopt;
    }
    Eigen::Matrix3d R_en;
    try {
        R_en = atlas::rotation_ecef_to_ned(origin);
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    }
    const Eigen::Vector3d disp_ned = R_en * solution.displacement_ecef_m;
    const Eigen::Matrix3d cov_ecef = solution.covariance.topLeftCorner<3, 3>();
    const Eigen::Matrix3d cov_ned =
        0.5 * ((R_en * cov_ecef * R_en.transpose()) + (R_en * cov_ecef * R_en.transpose()).transpose());
    Eigen::LLT<Eigen::Matrix3d> llt(cov_ned);
    if (!disp_ned.allFinite() || !cov_ned.allFinite() || llt.info() != Eigen::Success) {
        return std::nullopt;
    }
    return TdcpCalibrationInterval{
        solution.previous_reception_time,
        solution.current_reception_time,
        disp_ned,
        cov_ned};
}

/**
 * @brief Validate a 21-state TDCP-ESKF time-offset calibration policy.
 * @param policy Calibration policy.
 * @return True if all bounds, noise densities, priors and identifiability gates are valid.
 */
bool valid_tdcp_time_offset_policy(const TdcpTimeOffsetPolicy& policy) noexcept {
    constexpr double kMaxGridSegments = 10000.0;
    const bool valid_w = policy.weighting == CalibrationWeighting::StudentT ||
                         policy.weighting == CalibrationWeighting::SmoothHuber;
    const bool valid_q = !policy.initial_attitude_body_to_ned ||
                         (policy.initial_attitude_body_to_ned->coeffs().allFinite() &&
                          policy.initial_attitude_body_to_ned->norm() > 1e-6);
    const bool valid_win = !policy.evaluation_start_time || !policy.evaluation_end_time ||
                           (*policy.evaluation_end_time > *policy.evaluation_start_time);
    const double span = policy.max_offset_s - policy.min_offset_s;
    const bool valid_grid =
        std::isfinite(policy.min_offset_s) && std::isfinite(policy.max_offset_s) &&
        std::isfinite(span) && span > 0.0 &&
        std::isfinite(policy.coarse_step_s) && policy.coarse_step_s > 0.0 &&
        std::isfinite(policy.fine_half_window_s) && policy.fine_half_window_s > 0.0 &&
        std::isfinite(policy.fine_step_s) && policy.fine_step_s > 0.0 &&
        policy.fine_step_s <= policy.coarse_step_s &&
        span >= 2.0 * policy.coarse_step_s - 1e-12 &&
        policy.fine_half_window_s >= policy.fine_step_s - 1e-12 &&
        (span / policy.coarse_step_s) <= kMaxGridSegments &&
        ((2.0 * policy.fine_half_window_s) / policy.fine_step_s) <= kMaxGridSegments;
    const bool valid_boot = policy.bootstrap_samples == 0 || policy.bootstrap_samples >= 2;
    return valid_w && valid_q && valid_win && valid_grid && valid_boot &&
           std::isfinite(policy.gravity_mps2) && policy.gravity_mps2 > 0.0 &&
           std::isfinite(policy.gyro_noise_radps_per_sqrt_hz) &&
           policy.gyro_noise_radps_per_sqrt_hz > 0.0 &&
           std::isfinite(policy.accel_noise_mps2_per_sqrt_hz) &&
           policy.accel_noise_mps2_per_sqrt_hz > 0.0 &&
           std::isfinite(policy.gyro_bias_rw_radps_per_sqrt_s) &&
           policy.gyro_bias_rw_radps_per_sqrt_s >= 0.0 &&
           std::isfinite(policy.accel_bias_rw_mps2_per_sqrt_s) &&
           policy.accel_bias_rw_mps2_per_sqrt_s >= 0.0 &&
           std::isfinite(policy.lever_arm_rw_m_per_sqrt_s) &&
           policy.lever_arm_rw_m_per_sqrt_s >= 0.0 &&
           std::isfinite(policy.initial_velocity_sigma_mps) &&
           policy.initial_velocity_sigma_mps > 0.0 &&
           std::isfinite(policy.initial_tilt_sigma_rad) && policy.initial_tilt_sigma_rad > 0.0 &&
           std::isfinite(policy.initial_yaw_sigma_rad) && policy.initial_yaw_sigma_rad > 0.0 &&
           std::isfinite(policy.initial_accel_bias_sigma_mps2) &&
           policy.initial_accel_bias_sigma_mps2 > 0.0 &&
           std::isfinite(policy.initial_gyro_bias_sigma_radps) &&
           policy.initial_gyro_bias_sigma_radps > 0.0 &&
           policy.initial_lever_arm_body_m.allFinite() &&
           std::isfinite(policy.initial_lever_arm_sigma_m) &&
           policy.initial_lever_arm_sigma_m >= 0.0 &&
           std::isfinite(policy.tdcp_sigma_floor_m) && policy.tdcp_sigma_floor_m >= 0.0 &&
           std::isfinite(policy.student_t_dof) && policy.student_t_dof > 0.0 &&
           std::isfinite(policy.smooth_huber_delta) && policy.smooth_huber_delta > 0.0 &&
           std::isfinite(policy.max_imu_gap_s) && policy.max_imu_gap_s > 0.0 &&
           std::isfinite(policy.max_tdcp_coast_s) && policy.max_tdcp_coast_s >= 0.0 &&
           policy.min_evaluated_intervals > 0 &&
           std::isfinite(policy.min_dynamic_displacement_m) &&
           policy.min_dynamic_displacement_m >= 0.0 &&
           std::isfinite(policy.min_profile_curvature_inv_s2) &&
           policy.min_profile_curvature_inv_s2 > 0.0 &&
           policy.bootstrap_block_size > 0;
}

/**
 * @brief Evaluate the 21-state Delayed-State TDCP-ESKF at one candidate physical time offset.
 * @param imu_samples Strictly increasing 6-axis IMU samples on the uncalibrated anchor timeline.
 * @param tdcp_intervals Chronological non-overlapping TDCP displacement intervals in NED.
 * @param candidate_offset_s Candidate additive offset in seconds: t_imu_phys = t_imu_anchor + offset.
 * @param policy Filter, noise, weighting and evaluation window policy.
 * @return Evaluation diagnostics and per-epoch innovations, or nullopt on invalid input/failure.
 */
std::optional<TdcpEskfEvaluation> evaluate_tdcp_eskf_offset(
    const std::vector<ImuCalibrationSample>& imu_samples,
    const std::vector<TdcpCalibrationInterval>& tdcp_intervals,
    double candidate_offset_s,
    const TdcpTimeOffsetPolicy& policy) {
    if (!valid_tdcp_time_offset_policy(policy) || !std::isfinite(candidate_offset_s)) {
        return std::nullopt;
    }
    RawImuTrace imu;
    std::vector<RawTdcpInterval> intervals;
    std::size_t eval_count = 0;
    std::size_t dyn_count = 0;
    if (!prepare_traces(imu_samples, tdcp_intervals, candidate_offset_s, candidate_offset_s,
                        policy, imu, intervals, eval_count, dyn_count) ||
        intervals.empty() || eval_count == 0) {
        return std::nullopt;
    }
    const InitialEskfState init = resolve_initial_state(imu, intervals, candidate_offset_s, policy);
    return run_eskf_pass(imu, intervals, init, candidate_offset_s, policy);
}

/**
 * @brief Calibrate physical IMU-to-GNSS time offset via smooth profile likelihood on the 21-state TDCP-ESKF.
 * @param imu_samples Strictly increasing 6-axis IMU samples on the uncalibrated anchor timeline.
 * @param tdcp_intervals Chronological non-overlapping TDCP displacement intervals in NED.
 * @param policy Search grid, ESKF, weighting, identifiability and block-bootstrap policy.
 * @return Calibration result with optimal offset, profile/bootstrap uncertainties, and diagnostics.
 */
TdcpTimeOffsetCalibrationResult calibrate_tdcp_time_offset(
    const std::vector<ImuCalibrationSample>& imu_samples,
    const std::vector<TdcpCalibrationInterval>& tdcp_intervals,
    const TdcpTimeOffsetPolicy& policy) {
    TdcpTimeOffsetCalibrationResult result;
    if (!valid_tdcp_time_offset_policy(policy)) {
        return result;
    }

    RawImuTrace imu;
    std::vector<RawTdcpInterval> intervals;
    std::size_t eval_count = 0;
    std::size_t dyn_count = 0;
    if (!prepare_traces(imu_samples, tdcp_intervals, policy.min_offset_s, policy.max_offset_s,
                        policy, imu, intervals, eval_count, dyn_count)) {
        result.status = TimeOffsetCalibrationStatus::InvalidInput;
        return result;
    }
    result.evaluated_intervals = eval_count;
    result.dynamic_intervals = dyn_count;
    if (eval_count < policy.min_evaluated_intervals) {
        result.status = TimeOffsetCalibrationStatus::InsufficientData;
        return result;
    }
    if (dyn_count < policy.min_dynamic_intervals) {
        result.status = TimeOffsetCalibrationStatus::InsufficientExcitation;
        return result;
    }

    const double mid_offset = 0.5 * (policy.min_offset_s + policy.max_offset_s);
    const InitialEskfState init = resolve_initial_state(imu, intervals, mid_offset, policy);

    /* Stage 1: Coarse uniform profile sweep covering exact [min_offset_s, max_offset_s]. */
    const std::vector<double> coarse_grid =
        make_uniform_grid(policy.min_offset_s, policy.max_offset_s, policy.coarse_step_s);
    result.coarse_profile.reserve(coarse_grid.size());
    std::size_t best_coarse = 0;
    double best_coarse_nll = std::numeric_limits<double>::infinity();

    for (std::size_t i = 0; i < coarse_grid.size(); ++i) {
        const double dt = coarse_grid[i];
        const auto ev = run_eskf_pass(imu, intervals, init, dt, policy);
        if (!ev) {
            result.status = TimeOffsetCalibrationStatus::NumericalFailure;
            return result;
        }
        const TimeOffsetProfilePoint pt{
            dt, ev->student_t_nll, ev->smooth_huber_nll,
            ev->horizontal_median_m, ev->horizontal_rms_m, ev->final_lever_arm_body_m};
        result.coarse_profile.push_back(pt);
        const double obj = primary_nll(pt, policy.weighting);
        if (obj < best_coarse_nll) {
            best_coarse_nll = obj;
            best_coarse = i;
        }
    }

    if (best_coarse == 0 || best_coarse + 1 >= result.coarse_profile.size()) {
        result.status = TimeOffsetCalibrationStatus::BoundaryOptimum;
        result.optimal_offset_s = result.coarse_profile[best_coarse].offset_s;
        return result;
    }

    /* Stage 2: Fine uniform profile sweep around coarse minimum, collecting per-epoch NLL matrix. */
    const double coarse_opt = result.coarse_profile[best_coarse].offset_s;
    const double fine_lo = std::max(policy.min_offset_s, coarse_opt - policy.fine_half_window_s);
    const double fine_hi = std::min(policy.max_offset_s, coarse_opt + policy.fine_half_window_s);
    const std::vector<double> fine_xs = make_uniform_grid(fine_lo, fine_hi, policy.fine_step_s);
    const std::size_t n_fine = fine_xs.size();

    result.fine_profile.reserve(n_fine);
    std::vector<double> fine_ys;
    fine_ys.reserve(n_fine);
    std::vector<double> epoch_nll_matrix;
    epoch_nll_matrix.reserve(n_fine * eval_count);

    std::size_t best_fine = 0;
    double best_fine_nll = std::numeric_limits<double>::infinity();
    std::vector<double> row_nlls;

    for (std::size_t i = 0; i < n_fine; ++i) {
        const double dt = fine_xs[i];
        const auto ev = run_eskf_pass(imu, intervals, init, dt, policy, &row_nlls);
        if (!ev || row_nlls.size() != eval_count) {
            result.status = TimeOffsetCalibrationStatus::NumericalFailure;
            return result;
        }
        const TimeOffsetProfilePoint pt{
            dt, ev->student_t_nll, ev->smooth_huber_nll,
            ev->horizontal_median_m, ev->horizontal_rms_m, ev->final_lever_arm_body_m};
        result.fine_profile.push_back(pt);
        const double obj = primary_nll(pt, policy.weighting);
        fine_ys.push_back(obj);
        epoch_nll_matrix.insert(epoch_nll_matrix.end(), row_nlls.begin(), row_nlls.end());
        if (obj < best_fine_nll) {
            best_fine_nll = obj;
            best_fine = i;
        }
    }

    if (best_fine == 0 || best_fine + 1 >= n_fine) {
        result.status = TimeOffsetCalibrationStatus::BoundaryOptimum;
        result.optimal_offset_s = fine_xs[best_fine];
        return result;
    }

    double opt_dt = fine_xs[best_fine];
    double curvature = 0.0;
    if (!fit_local_quadratic(fine_xs, fine_ys, best_fine, opt_dt, curvature) ||
        curvature < policy.min_profile_curvature_inv_s2) {
        result.status = TimeOffsetCalibrationStatus::InsufficientExcitation;
        result.optimal_offset_s = fine_xs[best_fine];
        result.profile_curvature_inv_s2 = curvature;
        return result;
    }

    /* Final ESKF evaluation at the exact refined sub-grid optimum. */
    const auto opt_eval = run_eskf_pass(imu, intervals, init, opt_dt, policy);
    if (!opt_eval) {
        result.status = TimeOffsetCalibrationStatus::NumericalFailure;
        return result;
    }

    result.optimal_offset_s = opt_dt;
    result.profile_curvature_inv_s2 = curvature;
    result.profile_sigma_s = 1.0 / std::sqrt(curvature);
    result.optimal_evaluation = opt_eval;

    /* Stage 3: Deterministic stationary block-bootstrap over per-epoch NLL matrix. */
    if (policy.bootstrap_samples > 0 && eval_count > 0) {
        const std::size_t bsz = std::min(policy.bootstrap_block_size, eval_count);
        const std::size_t n_blocks = std::max<std::size_t>(1, eval_count / bsz);
        std::vector<double> block_nlls(n_fine * n_blocks, 0.0);
        for (std::size_t g = 0; g < n_fine; ++g) {
            for (std::size_t b = 0; b < n_blocks; ++b) {
                double sum = 0.0;
                for (std::size_t j = 0; j < bsz; ++j) {
                    sum += epoch_nll_matrix[g * eval_count + b * bsz + j];
                }
                block_nlls[g * n_blocks + b] = sum;
            }
        }

        std::mt19937_64 rng(policy.bootstrap_seed);
        std::uniform_int_distribution<std::size_t> pick(0, n_blocks - 1);
        std::vector<double> boot_opts;
        boot_opts.reserve(policy.bootstrap_samples);
        std::vector<double> tot(n_fine, 0.0);

        for (std::size_t s = 0; s < policy.bootstrap_samples; ++s) {
            std::fill(tot.begin(), tot.end(), 0.0);
            for (std::size_t b = 0; b < n_blocks; ++b) {
                const std::size_t chosen = pick(rng);
                for (std::size_t g = 0; g < n_fine; ++g) {
                    tot[g] += block_nlls[g * n_blocks + chosen];
                }
            }
            const auto min_it = std::min_element(tot.begin(), tot.end());
            const auto bi = static_cast<std::size_t>(min_it - tot.begin());
            double b_opt = fine_xs[bi];
            if (bi > 0 && bi + 1 < n_fine) {
                const double y0 = tot[bi - 1];
                const double y1 = tot[bi];
                const double y2 = tot[bi + 1];
                const double den = y0 - 2.0 * y1 + y2;
                if (den > 1e-12) {
                    const double step = 0.5 * (fine_xs[bi + 1] - fine_xs[bi - 1]);
                    const double frac = std::clamp(0.5 * (y0 - y2) / den, -1.0, 1.0);
                    b_opt = fine_xs[bi] + frac * step;
                }
            }
            boot_opts.push_back(b_opt);
        }

        std::sort(boot_opts.begin(), boot_opts.end());
        const double mean =
            std::accumulate(boot_opts.begin(), boot_opts.end(), 0.0) /
            static_cast<double>(boot_opts.size());
        double var_sum = 0.0;
        for (double v : boot_opts) {
            const double d = v - mean;
            var_sum += d * d;
        }
        const std::size_t n_b = boot_opts.size();
        result.bootstrap_median_s = (n_b % 2 == 1)
            ? boot_opts[n_b / 2]
            : 0.5 * (boot_opts[n_b / 2 - 1] + boot_opts[n_b / 2]);
        result.bootstrap_sigma_s =
            n_b > 1 ? std::sqrt(var_sum / static_cast<double>(n_b - 1)) : 0.0;
        const auto q_idx = [&](double q) -> std::size_t {
            const double pos = q * static_cast<double>(n_b - 1);
            return static_cast<std::size_t>(std::llround(std::clamp(pos, 0.0, static_cast<double>(n_b - 1))));
        };
        result.ci95_low_s = boot_opts[q_idx(0.025)];
        result.ci95_high_s = boot_opts[q_idx(0.975)];
    }

    result.status = TimeOffsetCalibrationStatus::Success;
    return result;
}

}
