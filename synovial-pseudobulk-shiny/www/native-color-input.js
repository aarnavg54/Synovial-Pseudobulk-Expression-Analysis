// Custom Shiny input binding for <input type="color"> swatches (Data Setup > Optional Group Colors).
(function() {
  var binding = new Shiny.InputBinding();
  $.extend(binding, {
    find: function(scope) { return $(scope).find('.native-color-input'); },
    getId: function(el) { return el.id; },
    getValue: function(el) { return el.value; },
    setValue: function(el, value) { el.value = value; },
    subscribe: function(el, callback) {
      $(el).on('change.nativeColorBinding input.nativeColorBinding', function() { callback(true); });
    },
    unsubscribe: function(el) { $(el).off('.nativeColorBinding'); },
    receiveMessage: function(el, data) {
      if (data.hasOwnProperty('value')) el.value = data.value;
      $(el).trigger('change');
    }
  });
  Shiny.inputBindings.register(binding, 'nativeColorBinding');
})();
