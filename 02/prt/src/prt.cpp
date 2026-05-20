#include <nori/integrator.h>
#include <nori/scene.h>
#include <nori/ray.h>
#include <filesystem/resolver.h>
#include <sh/spherical_harmonics.h>
#include <sh/default_image.h>
#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <random>
#include <stb_image.h>

NORI_NAMESPACE_BEGIN

namespace ProjEnv
{
    std::vector<std::unique_ptr<float[]>>
    LoadCubemapImages(const std::string &cubemapDir, int &width, int &height,
                      int &channel)
    {
        std::vector<std::string> cubemapNames{"posx.jpg", "negx.jpg", "posy.jpg",
                                              "negy.jpg", "posz.jpg", "negz.jpg"};
        std::vector<std::unique_ptr<float[]>> images(6);
        for (int i = 0; i < 6; i++)
        {
            std::string filename = cubemapDir + "/" + cubemapNames[i];
            int w, h, c;
            float *image = stbi_loadf(filename.c_str(), &w, &h, &c, 3);
            if (!image)
            {
                std::cout << "Failed to load image: " << filename << std::endl;
                exit(-1);
            }
            if (i == 0)
            {
                width = w;
                height = h;
                channel = c;
            }
            else if (w != width || h != height || c != channel)
            {
                std::cout << "Dismatch resolution for 6 images in cubemap" << std::endl;
                exit(-1);
            }
            images[i] = std::unique_ptr<float[]>(image);
        }
        return images;
    }

    const Eigen::Vector3f cubemapFaceDirections[6][3] = {
        {{0, 0, 1}, {0, -1, 0}, {1, 0, 0}},    // posx
        {{0, 0, 1}, {0, -1, 0}, {-1, 0, 0}},   // negx
        {{1, 0, 0}, {0, 0, 1}, {0, 1, 0}},     // posy
        {{1, 0, 0}, {0, 0, -1}, {0, -1, 0}},   // negy
        {{1, 0, 0}, {0, -1, 0}, {0, 0, 1}},    // posz
        {{-1, 0, 0}, {0, -1, 0}, {0, 0, -1}},  // negz
    };

    float CalcPreArea(const float &x, const float &y)
    {
        return static_cast<float>(std::atan2(x * y, std::sqrt(x * x + y * y + 1.0f)));
    }

    float CalcArea(const int &u_, const int &v_, const int &width,
                   const int &height)
    {
        // transform from [0..res - 1] to [- (1 - 1 / res) .. (1 - 1 / res)]
        // ( 0.5 is for texel center addressing)
        float u = (2.0f * (u_ + 0.5f) / width) - 1.0f;
        float v = (2.0f * (v_ + 0.5f) / height) - 1.0f;

        // shift from a demi texel, mean 1.0 / size  with u and v in [-1..1]
        float invResolutionW = 1.0f / width;
        float invResolutionH = 1.0f / height;

        // u and v are the -1..1 texture coordinate on the current face.
        // get projected area for this texel
        float x0 = u - invResolutionW;
        float y0 = v - invResolutionH;
        float x1 = u + invResolutionW;
        float y1 = v + invResolutionH;
        float angle = CalcPreArea(x0, y0) - CalcPreArea(x0, y1) -
                      CalcPreArea(x1, y0) + CalcPreArea(x1, y1);

        return angle;
    }

    // template <typename T> T ProjectSH() {}

    template <size_t SHOrder>
    std::vector<Eigen::Array3f> PrecomputeCubemapSH(const std::vector<std::unique_ptr<float[]>> &images,
                                                    const int &width, const int &height,
                                                    const int &channel)
    {
        std::vector<Eigen::Vector3f> cubemapDirs;
        cubemapDirs.reserve(6 * width * height);
        for (int i = 0; i < 6; i++)
        {
            Eigen::Vector3f faceDirX = cubemapFaceDirections[i][0];
            Eigen::Vector3f faceDirY = cubemapFaceDirections[i][1];
            Eigen::Vector3f faceDirZ = cubemapFaceDirections[i][2];
            for (int y = 0; y < height; y++)
            {
                for (int x = 0; x < width; x++)
                {
                    float u = 2.0f * ((x + 0.5f) / width) - 1.0f;
                    float v = 2.0f * ((y + 0.5f) / height) - 1.0f;
                    Eigen::Vector3f dir = (faceDirX * u + faceDirY * v + faceDirZ).normalized();
                    cubemapDirs.push_back(dir);
                }
            }
        }
        constexpr int SHNum = (SHOrder + 1) * (SHOrder + 1);
        std::vector<Eigen::Array3f> SHCoeffiecents(SHNum);
        for (int i = 0; i < SHNum; i++)
            SHCoeffiecents[i] = Eigen::Array3f(0);
        float sumWeight = 0;
        for (int i = 0; i < 6; i++)
        {
            for (int y = 0; y < height; y++)
            {
                for (int x = 0; x < width; x++)
                {
                    Eigen::Vector3d dir = cubemapDirs[i * width * height + y * width + x].cast<double>().normalized();
                    int index = (y * width + x) * channel;
                    Eigen::Array3f Le(images[i][index + 0], images[i][index + 1],
                                      images[i][index + 2]);
                    float weight = CalcArea(x, y, width, height);
                    sumWeight += weight;

                    for (int l = 0; l <= SHOrder; l++)
                    {
                        for (int m = -l; m <= l; m++)
                        {
                            int shIndex = sh::GetIndex(l, m);
                            double shValue = sh::EvalSH(l, m, dir);
                            SHCoeffiecents[shIndex] += Le * static_cast<float>(shValue * weight);
                        }
                    }
                }
            }
        }
        std::cout << "Cubemap texel solid angle sum: " << sumWeight << std::endl;
        return SHCoeffiecents;
    }
}

class PRTIntegrator : public Integrator
{
public:
    static constexpr int SHOrder = 2;
    static constexpr int SHCoeffLength = (SHOrder + 1) * (SHOrder + 1);

    enum class Type
    {
        Unshadowed = 0,
        Shadowed = 1,
        Interreflection = 2
    };

    PRTIntegrator(const PropertyList &props)
    {
        /* No parameters this time */
        m_SampleCount = props.getInteger("PRTSampleCount", 100);
        m_CubemapPath = props.getString("cubemap");
        auto type = props.getString("type", "unshadowed");
        if (type == "unshadowed")
        {
            m_Type = Type::Unshadowed;
        }
        else if (type == "shadowed")
        {
            m_Type = Type::Shadowed;
        }
        else if (type == "interreflection")
        {
            m_Type = Type::Interreflection;
            m_Bounce = props.getInteger("bounce", 1);
        }
        else
        {
            throw NoriException("Unsupported type: %s.", type);
        }
    }

    virtual void preprocess(const Scene *scene) override
    {

        // Here only compute one mesh
        const auto mesh = scene->getMeshes()[0];
        // Projection environment
        auto cubePath = getFileResolver()->resolve(m_CubemapPath);
        auto lightPath = cubePath / "light.txt";
        auto transPath = cubePath / "transport.txt";
        std::ofstream lightFout(lightPath.str());
        std::ofstream fout(transPath.str());
        int width, height, channel;
        std::vector<std::unique_ptr<float[]>> images =
            ProjEnv::LoadCubemapImages(cubePath.str(), width, height, channel);
        auto envCoeffs = ProjEnv::PrecomputeCubemapSH<SHOrder>(images, width, height, channel);
        m_LightCoeffs.resize(3, SHCoeffLength);
        for (size_t i = 0; i < envCoeffs.size(); i++)
        {
            lightFout << (envCoeffs)[i].x() << " " << (envCoeffs)[i].y() << " " << (envCoeffs)[i].z() << std::endl;
            m_LightCoeffs.col(i) = (envCoeffs)[i].matrix();
        }
        std::cout << "Computed light sh coeffs from: " << cubePath.str() << " to: " << lightPath.str() << std::endl;
        // Projection transport
        m_TransportSHCoeffs.resize(SHCoeffLength, mesh->getVertexCount());
        fout << mesh->getVertexCount() << std::endl;
        for (uint32_t i = 0; i < mesh->getVertexCount(); i++)
        {
            const Point3f &v = mesh->getVertexPositions().col(i);
            const Normal3f &n = mesh->getVertexNormals().col(i);
            auto shFunc = [&](double phi, double theta) -> double {
                Eigen::Array3d d = sh::ToVector(phi, theta);
                const Vector3f wi = d.cast<float>().matrix().normalized();
                const Normal3f normal = n.normalized();
                double cosine = std::max(0.0, static_cast<double>(normal.dot(wi)));

                if (cosine <= 0.0)
                    return 0.0;

                if (m_Type == Type::Unshadowed)
                    return cosine;

                Ray3f ray(v + normal * Epsilon, wi);
                return scene->rayIntersect(ray) ? 0.0 : cosine;
            };
            auto shCoeff = sh::ProjectFunction(SHOrder, shFunc, m_SampleCount);
            for (size_t j = 0; j < shCoeff->size(); j++)
            {
                m_TransportSHCoeffs.col(i).coeffRef(j) = static_cast<float>((*shCoeff)[j]);
            }
        }
        if (m_Type == Type::Interreflection)
        {
            Eigen::MatrixXf directSHCoeffs = m_TransportSHCoeffs;
            Eigen::MatrixXf previousSHCoeffs = m_TransportSHCoeffs;
            int sampleSide = std::max(1, static_cast<int>(std::floor(std::sqrt(m_SampleCount))));
            int actualSampleCount = sampleSide * sampleSide;
            double sampleWeight = 4.0 * M_PI / actualSampleCount;
            std::mt19937 gen(42);
            std::uniform_real_distribution<double> rng(0.0, 1.0);

            for (int bounce = 0; bounce < m_Bounce; bounce++)
            {
                Eigen::MatrixXf interreflectionSHCoeffs =
                    Eigen::MatrixXf::Zero(SHCoeffLength, mesh->getVertexCount());

                for (uint32_t i = 0; i < mesh->getVertexCount(); i++)
                {
                    const Point3f &v = mesh->getVertexPositions().col(i);
                    const Normal3f normal = mesh->getVertexNormals().col(i).normalized();

                    for (int t = 0; t < sampleSide; t++)
                    {
                        for (int p = 0; p < sampleSide; p++)
                        {
                            double alpha = (t + rng(gen)) / sampleSide;
                            double beta = (p + rng(gen)) / sampleSide;
                            double phi = 2.0 * M_PI * beta;
                            double theta = std::acos(2.0 * alpha - 1.0);
                            Eigen::Array3d d = sh::ToVector(phi, theta);
                            const Vector3f wi = d.cast<float>().matrix().normalized();
                            float cosine = std::max(0.0f, normal.dot(wi));
                            if (cosine <= 0.0f)
                                continue;

                            Intersection its;
                            Ray3f ray(v + normal * Epsilon, wi);
                            if (scene->rayIntersect(ray, its))
                            {
                                uint32_t idx0 = static_cast<uint32_t>(its.tri_index.x());
                                uint32_t idx1 = static_cast<uint32_t>(its.tri_index.y());
                                uint32_t idx2 = static_cast<uint32_t>(its.tri_index.z());
                                Eigen::VectorXf hitSH =
                                    its.bary.x() * previousSHCoeffs.col(idx0) +
                                    its.bary.y() * previousSHCoeffs.col(idx1) +
                                    its.bary.z() * previousSHCoeffs.col(idx2);

                                interreflectionSHCoeffs.col(i) +=
                                    hitSH * static_cast<float>(cosine * sampleWeight);
                            }
                        }
                    }
                }

                m_TransportSHCoeffs = directSHCoeffs + interreflectionSHCoeffs;
                previousSHCoeffs = m_TransportSHCoeffs;
            }
        }

        // Save in face format
        for (uint32_t f = 0; f < mesh->getTriangleCount(); f++)
        {
            const MatrixXu &F = mesh->getIndices();
            uint32_t idx0 = F(0, f), idx1 = F(1, f), idx2 = F(2, f);
            for (int j = 0; j < SHCoeffLength; j++)
            {
                fout << m_TransportSHCoeffs.col(idx0).coeff(j) << " ";
            }
            fout << std::endl;
            for (int j = 0; j < SHCoeffLength; j++)
            {
                fout << m_TransportSHCoeffs.col(idx1).coeff(j) << " ";
            }
            fout << std::endl;
            for (int j = 0; j < SHCoeffLength; j++)
            {
                fout << m_TransportSHCoeffs.col(idx2).coeff(j) << " ";
            }
            fout << std::endl;
        }
        std::cout << "Computed SH coeffs"
                  << " to: " << transPath.str() << std::endl;
    }

    Color3f Li(const Scene *scene, Sampler *sampler, const Ray3f &ray) const
    {
        Intersection its;
        if (!scene->rayIntersect(ray, its))
            return Color3f(0.0f);

        const uint32_t idx0 = static_cast<uint32_t>(its.tri_index.x()),
                       idx1 = static_cast<uint32_t>(its.tri_index.y()),
                       idx2 = static_cast<uint32_t>(its.tri_index.z());
        const Eigen::Matrix<Vector3f::Scalar, SHCoeffLength, 1> sh0 = m_TransportSHCoeffs.col(idx0),
                                                                sh1 = m_TransportSHCoeffs.col(idx1),
                                                                sh2 = m_TransportSHCoeffs.col(idx2);
        const Eigen::Matrix<Vector3f::Scalar, SHCoeffLength, 1> rL = m_LightCoeffs.row(0), gL = m_LightCoeffs.row(1), bL = m_LightCoeffs.row(2);

        Color3f c0 = Color3f(rL.dot(sh0), gL.dot(sh0), bL.dot(sh0)),
                c1 = Color3f(rL.dot(sh1), gL.dot(sh1), bL.dot(sh1)),
                c2 = Color3f(rL.dot(sh2), gL.dot(sh2), bL.dot(sh2));

        const Vector3f &bary = its.bary;
        Color3f c = bary.x() * c0 + bary.y() * c1 + bary.z() * c2;
        return c;
    }

    std::string toString() const
    {
        return "PRTIntegrator[]";
    }

private:
    Type m_Type;
    int m_Bounce = 1;
    int m_SampleCount = 100;
    std::string m_CubemapPath;
    Eigen::MatrixXf m_TransportSHCoeffs;
    Eigen::MatrixXf m_LightCoeffs;
};

NORI_REGISTER_CLASS(PRTIntegrator, "prt");
NORI_NAMESPACE_END
