/**
 * @file Rotating_Frame.ino
 * @brief Spin-up qubit in a quantizing field, switched between the lab and rotating frames.
 *
 * - The quantising field B always points along BlochVector(0, 0), the bead's north pole.
 * - LABORATORY frame (start): the spin starts in the up state, an eigenstate of B, so
 *   nothing moves yet; a tipped state precesses around B at LARMOR_FREQ_HZ.
 * - Tap once: switch to the ROTATING frame, co-rotating with the Larmor precession.
 *   The precession stops; the only visible motion is the one induced by the user.
 * - Tap again: switch back to the lab frame, where the precession resumes.
 * - The logical state is the tilt: the angle between the state and spin up. It is
 *   frame-independent, so it is always computed in the rotating frame and shared by
 *   both frames. There the state stays on a fixed meridian and the user's rotation
 *   only changes the tilt, around the meridian's axis, which lies in the bead's
 *   x-y plane. Near spin up (or spin down), where the meridian is undefined, it
 *   re-locks perpendicular to the rotation, so turning the bead by 90 degrees
 *   always tips the state by 90 degrees, to the equator, in either frame.
 *   A rotation about B induces no drive.
 * - The lab frame shows the same tilt with the Larmor precession added on top: the
 *   azimuth keeps precessing while the bead is turned. Tapping to the rotating
 *   frame freezes the azimuth where it is; tapping back resumes the precession.
 * - Shaking the bead resets the state back to spin up; the frame stays as it was.
 */

#include <Qbead.h>
#include <internal/QbeadUtils.h>

using namespace Qbead;

Qbead::Qbead bead;

// ---------------- Tunables ----------------
static const float LARMOR_FREQ_HZ = 0.25f;   // precession frequency (1 turn per 4 s)
static const float LARMOR_SIGN = +1.f;       // +1: counter-clockwise around B, -1: clockwise
static const float GYRO_MIN_DPS = 1e-3f;     // ignore rotation below this rate
static const float RABI_MIN_TRANSVERSE_FRACTION = 0.34f; // treat rotations within ~20 degrees of B as pure about-B spins
static const float POLE_RELOCK_BAND_DEG = 3.f; // re-lock the meridian within this band of spin up/down
static const uint32_t TAP_LOCKOUT_MS = 400;  // ignore repeated taps within this window
static const uint32_t FRAME_INTERVAL_MS = 20; // LED refresh period (50 Hz)

static const uint32_t LAB_STATE_COLOR = color(255, 60, 0);       // orange in the lab frame
static const uint32_t ROTATING_STATE_COLOR = color(0, 120, 255); // blue in the rotating frame
static const uint32_t B_FIELD_COLOR = color(40, 40, 40);         // dim white marker on the B axis

// ---------------- State ----------------
const BlochVector up(0, 0); // quantising field direction, always the bead's north pole
// The logical state lives in the rotating frame: a tilt away from spin up along a
// fixed meridian. The lab frame shows the same tilt with the Larmor precession added.
float tiltDeg = 0.f;           // angle of the state from spin up (the Rabi coordinate)
float meridianPhi = 0.f;       // azimuth of the rotating-frame meridian
float labPhase = 0.f;          // Larmor precession accumulated since entering the lab frame
bool inRotatingFrame = false;  // false = lab frame (precession on), true = rotating frame
uint32_t lastMicros = 0;
uint32_t lastTapMs = 0;
uint32_t lastFrameMs = 0;

// ---------------- Helpers ----------------

/** Bias-corrected gyro rate in the sphere frame, in deg/s (same mapping as Qbead::readIMU). */
void readGyroSphereDps(float out[3])
{
    const float chip[3] = {bead.imu.readFloatGyroX(), bead.imu.readFloatGyroY(), bead.imu.readFloatGyroZ()};
    out[0] = (1 - 2 * bead.sx) * (chip[bead.ix] - bead.gyroBiasDps[bead.ix]);
    out[1] = (1 - 2 * bead.sy) * (chip[bead.iy] - bead.gyroBiasDps[bead.iy]);
    out[2] = (1 - 2 * bead.sz) * (chip[bead.iz] - bead.gyroBiasDps[bead.iz]);
}

/**
 * Rabi drive from the user's rotation, always computed in the rotating frame: the
 * tilt it produces is frame-independent, so the same update serves both frames.
 * The state stays on its meridian and only the tilt changes, by the component of
 * the bead's rotation around the meridian axis k = (-sin(meridianPhi), cos(meridianPhi), 0),
 * which lies in the bead's x-y plane. The state is held fixed in the room while the
 * bead turns, so it counter-rotates. Near spin up or spin down, where the meridian is
 * undefined, the meridian re-locks perpendicular to the rotation, so any transverse
 * rotation tips the state in the direction the bead is physically tipped: turning
 * the bead by 90 degrees always takes the state to the equator. A rotation about B
 * induces no drive.
 */
void applyUserRotation(float dt)
{
    float w[3];
    readGyroSphereDps(w);
    const float rateDps = sqrtf(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    if (rateDps < GYRO_MIN_DPS)
        return; // no rotation at all
    const float transverseDps = sqrtf(w[0] * w[0] + w[1] * w[1]); // B is the bead's z axis
    if (transverseDps < RABI_MIN_TRANSVERSE_FRACTION * rateDps)
        return; // ~about-B spin: no Rabi drive

    // Near the poles the meridian is undefined: lock it so the state tips the way the
    // bead's rotation physically tips it.
    const float tiltMod = modulo(tiltDeg, 360.f);
    if (min(tiltMod, fabsf(180.f - tiltMod)) < POLE_RELOCK_BAND_DEG)
        meridianPhi = toDegrees(atan2f(w[0], -w[1])); // k points against the transverse rotation

    const float kx = -sin_deg(meridianPhi);
    const float ky = cos_deg(meridianPhi);
    tiltDeg = modulo(tiltDeg - (w[0] * kx + w[1] * ky) * dt, 360.f);
}

/** Boot state: spin up in the lab frame. (A shake resets only the tilt, not the frame.) */
void resetState()
{
    tiltDeg = 0.f;
    labPhase = 0.f;
    inRotatingFrame = true;
}

void render()
{
    const float phi = inRotatingFrame ? meridianPhi : meridianPhi + labPhase;
    const BlochVector displayed(tiltDeg, phi); // wraps tilt > 180 onto the opposite side of the meridian
    bead.clear();
    bead.setBloch_deg(up, B_FIELD_COLOR); // drawn first so the state wins if it sits on the pole
    bead.setBloch_deg(displayed, inRotatingFrame ? ROTATING_STATE_COLOR : LAB_STATE_COLOR);
    bead.show();
}

// ---------------- Arduino entry points ----------------

void setup()
{
    bead.begin();
    bead.setBrightness(25);
    resetState();
    lastMicros = micros();
    Serial.println("[INFO]{ROTFRAME} Lab frame: spin up in the quantizing field. Tap for the rotating frame.");
}

void loop()
{
    // Must run every loop and before the gesture checks: it learns the gyro bias,
    // feeds the gravity and shake trackers, and records pending tap directions.
    bead.readIMU(false);

    const uint32_t nowUs = micros();
    const float dt = (nowUs - lastMicros) * 1e-6f;
    lastMicros = nowUs;
    const uint32_t nowMs = millis();

    // Shake resets the state back to spin up; the frame is unchanged.
    if (bead.wasShaken())
    {
        tiltDeg = 0.f;
        Serial.println("[INFO]{ROTFRAME} Shake: state reset to spin up.");
    }

    // Tap toggles between the lab frame and the rotating frame.
    if (bead.wasTapped() && nowMs - lastTapMs > TAP_LOCKOUT_MS)
    {
        lastTapMs = nowMs;
        inRotatingFrame = !inRotatingFrame;
        if (inRotatingFrame)
        {
            meridianPhi = modulo(meridianPhi + labPhase, 360.f); // freeze the azimuth as currently shown
            labPhase = 0.f;
        }
        Serial.println(inRotatingFrame
                           ? "[INFO]{ROTFRAME} Rotating frame: precession stopped; only user-induced Rabi motion shows."
                           : "[INFO]{ROTFRAME} Lab frame: Larmor precession resumed around up.");
    }

    // In the lab frame the shown azimuth precesses around B; in the rotating frame it does not.
    if (!inRotatingFrame)
    {
        labPhase += LARMOR_SIGN * 360.f * LARMOR_FREQ_HZ * dt;
    }

    // The user's rotation performs only Rabi-like motion (a tilt change), in both frames.
    applyUserRotation(dt);

    if (nowMs - lastFrameMs >= FRAME_INTERVAL_MS)
    {
        lastFrameMs = nowMs;
        render();
    }
}
