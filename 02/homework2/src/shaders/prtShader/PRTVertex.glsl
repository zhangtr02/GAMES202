#ifdef GL_ES
precision mediump float;
#endif

attribute vec3 aVertexPosition;
attribute mat3 aPrecomputeLT;

uniform mat4 uModelMatrix;
uniform mat4 uViewMatrix;
uniform mat4 uProjectionMatrix;
uniform mat3 uPrecomputeLR;
uniform mat3 uPrecomputeLG;
uniform mat3 uPrecomputeLB;

varying highp vec3 vColor;

float dotSH(mat3 lightSH, mat3 transportSH) {
  return dot(lightSH[0], transportSH[0]) +
         dot(lightSH[1], transportSH[1]) +
         dot(lightSH[2], transportSH[2]);
}

void main(void) {
  vec3 color = vec3(
    dotSH(uPrecomputeLR, aPrecomputeLT),
    dotSH(uPrecomputeLG, aPrecomputeLT),
    dotSH(uPrecomputeLB, aPrecomputeLT)
  );

  vColor = pow(max(color, vec3(0.0)), vec3(1.0 / 2.2));

  gl_Position = uProjectionMatrix * uViewMatrix * uModelMatrix *
                vec4(aVertexPosition, 1.0);
}
