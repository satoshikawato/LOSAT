// Diagnostic of the WebKit stall (line WQA, D49), never merged: the E2E config without its web server
// (the zz-d49 specs serve their own pages).
import base from './playwright.config';

export default { ...base, webServer: undefined, testMatch: /zz-d49-.*\.spec\.ts/ };
