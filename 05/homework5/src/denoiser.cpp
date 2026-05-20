#include "denoiser.h"

#include <algorithm>
#include <cmath>

namespace {
Float3 SafeNormalize(const Float3 &v, const Float3 &fallback = Float3(0.f, 0.f, 1.f)) {
    float length = Length(v);
    return length > 1e-6f ? v / length : fallback;
}
} // namespace

Denoiser::Denoiser() : m_useTemportal(false) {}

void Denoiser::Reprojection(const FrameInfo &frameInfo) {
    int height = m_accColor.m_height;
    int width = m_accColor.m_width;
    Matrix4x4 preWorldToScreen =
        m_preFrameInfo.m_matrix[m_preFrameInfo.m_matrix.size() - 1];
#pragma omp parallel for
    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            bool valid = false;
            Float3 color(0.f);
            int objectId = static_cast<int>(std::round(frameInfo.m_id(x, y)));

            if (objectId >= 0 && objectId < static_cast<int>(frameInfo.m_matrix.size()) - 2 &&
                objectId < static_cast<int>(m_preFrameInfo.m_matrix.size()) - 2) {
                Matrix4x4 curLocalToWorld = frameInfo.m_matrix[objectId];
                Matrix4x4 preLocalToWorld = m_preFrameInfo.m_matrix[objectId];

                Float3 curWorld = frameInfo.m_position(x, y);
                Float3 local = Inverse(curLocalToWorld)(curWorld, Float3::Point);
                Float3 preWorld = preLocalToWorld(local, Float3::Point);
                Float3 preScreen = preWorldToScreen(preWorld, Float3::Point);

                int preX = static_cast<int>(std::round(preScreen.x));
                int preY = static_cast<int>(std::round(preScreen.y));

                if (0 <= preX && preX < width && 0 <= preY && preY < height) {
                    int preObjectId =
                        static_cast<int>(std::round(m_preFrameInfo.m_id(preX, preY)));
                    if (preObjectId == objectId) {
                        valid = true;
                        color = m_accColor(preX, preY);
                    }
                }
            }

            m_valid(x, y) = valid;
            m_misc(x, y) = color;
        }
    }
    std::swap(m_misc, m_accColor);
}

void Denoiser::TemporalAccumulation(const Buffer2D<Float3> &curFilteredColor) {
    int height = m_accColor.m_height;
    int width = m_accColor.m_width;
    int kernelRadius = 3;
#pragma omp parallel for
    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            Float3 mean(0.f);
            Float3 variance(0.f);
            float count = 0.f;

            for (int yy = std::max(0, y - kernelRadius);
                 yy <= std::min(height - 1, y + kernelRadius); yy++) {
                for (int xx = std::max(0, x - kernelRadius);
                     xx <= std::min(width - 1, x + kernelRadius); xx++) {
                    Float3 color = RGB2YCoCg(curFilteredColor(xx, yy));
                    mean += color;
                    variance += color * color;
                    count += 1.f;
                }
            }

            mean /= count;
            variance = Max(variance / count - mean * mean, Float3(0.f));
            Float3 sigma = SafeSqrt(variance);

            Float3 color = m_accColor(x, y);
            float alpha = m_valid(x, y) ? m_alpha : 1.0f;
            if (m_valid(x, y)) {
                Float3 colorYCoCg = RGB2YCoCg(color);
                colorYCoCg =
                    Clamp(colorYCoCg, mean - sigma * m_colorBoxK, mean + sigma * m_colorBoxK);
                color = YCoCg2RGB(colorYCoCg);
            }

            m_misc(x, y) = Lerp(color, curFilteredColor(x, y), alpha);
        }
    }
    std::swap(m_misc, m_accColor);
}

Buffer2D<Float3> Denoiser::Filter(const FrameInfo &frameInfo) {
    int height = frameInfo.m_beauty.m_height;
    int width = frameInfo.m_beauty.m_width;
    Buffer2D<Float3> filteredImage = CreateBuffer2D<Float3>(width, height);
    int kernelRadius = 16;
#pragma omp parallel for
    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            Float3 centerColor = frameInfo.m_beauty(x, y);
            Float3 centerNormal = SafeNormalize(frameInfo.m_normal(x, y));
            Float3 centerPosition = frameInfo.m_position(x, y);

            Float3 colorSum(0.f);
            float weightSum = 0.f;

            for (int yy = std::max(0, y - kernelRadius);
                 yy <= std::min(height - 1, y + kernelRadius); yy++) {
                for (int xx = std::max(0, x - kernelRadius);
                     xx <= std::min(width - 1, x + kernelRadius); xx++) {
                    Float3 sampleColor = frameInfo.m_beauty(xx, yy);
                    Float3 sampleNormal = SafeNormalize(frameInfo.m_normal(xx, yy));
                    Float3 samplePosition = frameInfo.m_position(xx, yy);

                    float coordWeight =
                        (Sqr(static_cast<float>(xx - x)) + Sqr(static_cast<float>(yy - y))) /
                        (2.0f * Sqr(m_sigmaCoord));
                    float colorWeight =
                        SqrDistance(centerColor, sampleColor) / (2.0f * Sqr(m_sigmaColor));

                    float normalDot =
                        std::min(std::max(Dot(centerNormal, sampleNormal), -1.0f), 1.0f);
                    float normalDistance = std::acos(normalDot);
                    float normalWeight =
                        Sqr(normalDistance) / (2.0f * Sqr(m_sigmaNormal));

                    Float3 deltaPosition = samplePosition - centerPosition;
                    float deltaLength = Length(deltaPosition);
                    float planeDistance = 0.0f;
                    if (deltaLength > 1e-6f) {
                        planeDistance = Dot(centerNormal, deltaPosition / deltaLength);
                    }
                    float planeWeight = Sqr(planeDistance) / (2.0f * Sqr(m_sigmaPlane));

                    float weight =
                        std::exp(-(coordWeight + colorWeight + normalWeight + planeWeight));
                    colorSum += sampleColor * weight;
                    weightSum += weight;
                }
            }

            filteredImage(x, y) =
                weightSum > 0.0f ? colorSum / weightSum : centerColor;
        }
    }
    return filteredImage;
}

void Denoiser::Init(const FrameInfo &frameInfo, const Buffer2D<Float3> &filteredColor) {
    m_accColor.Copy(filteredColor);
    int height = m_accColor.m_height;
    int width = m_accColor.m_width;
    m_misc = CreateBuffer2D<Float3>(width, height);
    m_valid = CreateBuffer2D<bool>(width, height);
}

void Denoiser::Maintain(const FrameInfo &frameInfo) { m_preFrameInfo = frameInfo; }

Buffer2D<Float3> Denoiser::ProcessFrame(const FrameInfo &frameInfo) {
    // Filter current frame
    Buffer2D<Float3> filteredColor;
    filteredColor = Filter(frameInfo);

    // Reproject previous frame color to current
    if (m_useTemportal) {
        Reprojection(frameInfo);
        TemporalAccumulation(filteredColor);
    } else {
        Init(frameInfo, filteredColor);
    }

    // Maintain
    Maintain(frameInfo);
    if (!m_useTemportal) {
        m_useTemportal = true;
    }
    return m_accColor;
}
