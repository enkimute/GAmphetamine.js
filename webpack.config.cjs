const path = require('path');
const TerserPlugin = require('terser-webpack-plugin');

module.exports = ['umd', 'module'].map(target => ({
  mode: 'production',
  devtool: 'source-map',
  entry: './src/GAmphetamine.js',
  output: {
    path: path.resolve(__dirname, 'dist'),
    filename: target === 'umd' ? 'GAmphetamine.umd.js' : 'GAmphetamine.js',
    libraryTarget: target,
    ...(target === 'umd' && {
      library: 'GAmphetamine',
      globalObject: 'this',
      umdNamedDefine: true,
    }),
  },
  // Operator dispatch reads parameter names. Generated code uses function and class names.
  optimization: {
    minimizer: [new TerserPlugin({
      terserOptions: { mangle: false, keep_fnames: true, keep_classnames: true },
    })],
  },
  experiments: target === 'module' ? { outputModule: true } : undefined,
}));
